# khmer（master 快照）：多表 Count-Min Sketch 计数 + 在线 diginorm（源码分析）

> 整理于 2026-08-24，纯源码分析。参考项目 dib-lab/khmer，压缩包
> `/home/wangq/Downloads/khmer-master.zip`（解压于 `/tmp/refs/khmer/`，2019-03
> 快照，CHANGELOG 处于 Unreleased 状态，Python + C++ 双语言）。关联：
> [fq-trim-replace.md](../design/fq-trim-replace.md)（`fq norm` 的 bbnorm 方案
> 对照；该文档此前已承诺本文档，2026-08-24 补齐）、[fairy.md](fairy.md)
> （FracMinHash 稀疏采样，与 khmer 同属 reads 归一化/采样路线）。

## 1. 概况

khmer 是 k-mer 计数与 reads 处理的 Python/C++ 库：Python 壳（`khmer/`）+ C++
核心（`src/oxli/`，新库；`src/khmer/` 仅 Cython 包装）。核心数据结构是
**Countgraph**——多表 Count-Min Sketch 风格的计数哈希表，支持 Byte/Nibble/Bit
三种存储密度；其上构建了 **diginorm**（digital normalization，`normalize-by-median.py`）
等 reads 归一化工具。

默认参数：`k=32`、`n_tables=4`、`max_tablesize=1e6`（`khmer_args.py`），
diginorm `desired_coverage=20`。哈希：murmur（oxli 新实现）/ cyclic（旧）。

**一句话**：**Countgraph = n_tables 张独立素数大小计数表的 Count-Min Sketch，
add 时所有表同增、查询时取各表计数最小值（低估不虚高）**；**diginorm = 在线单遍，
逐 read 批（单端 1 条 / 双端 2 条）取 k-mer 计数中位数，低于 desired_coverage
则保留整批并把自己的 k-mer 计入图**。

```
reads → normalize-by-median.py
  ├─ 清洗：序列转大写、N→A（cleaned_seq）
  ├─ ReadBundle（单端 1 条 / 双端 2 条）
  ├─ coverages_at_least：batch 内每条 read 调 median_at_least(graph, cutoff)
  │    ├─ 取 read 全部 k-mer 的哈希 → 查 Countgraph（多表取 min）
  │    └─ 优化：只需半数以上 k-mer ≥ cutoff 即判“覆盖达标”（提前返回）
  ├─ 任一 read 不达标 → 保留整批：consume（各 k-mer add 进图）+ 输出
  └─ 全部达标 → 丢弃（整批），不消耗
```

| 核心块 | 机制 | 详见 |
| :--- | :--- | :--- |
| Countgraph | 多表 Count-Min Sketch；Byte/Nibble/Bit 存储；`get_count` 取 min | §3 |
| 哈希 | murmur64（新 oxli）/ cyclic（旧）；k-mer 2-bit 编码 | §3 |
| diginorm | 在线单遍、批保留语义、`median_at_least` 优化 | §4 |

## 2. 数据流与入口

`scripts/normalize-by-median.py`：

- `Normalizer.__call__(is_paired, read0, read1)`：组 `ReadBundle` → 若
  `not batch.coverages_at_least(countgraph, desired_coverage)` 则逐 read
  `countgraph.consume(cleaned_seq)` 并 yield（保留）。
- `ReadBundle.coverages_at_least`（`khmer/utils.py`）：对批内每条 read 调
  `graph.median_at_least(seq, coverage)`，全部达标才返回 True。
- 关键语义：**双端共进退**——任一端低于阈值则两端都保留；注释明确这样能
  保留完整片段并帮助重复区保留。
- 报告：每 100k read 输出 kept/total 比例；可 `-s` 保存 / `-l` 加载图。

## 3. Countgraph(hashtable.cc / storage.hh)

### 3.1 多表 Count-Min Sketch

`Hashtable`（`hashtable.hh`）持有 k-mer 哈希与 `Storage`；`Countgraph` 用
`ByteStorage`/`NibbleStorage`（计数），`Nodegraph` 用 `BitStorage`（存在性）。

```cpp
// storage.hh：add 与 get_count（ByteStorage 同构）
bool add(HashIntoType khash) {            // 所有表对应位 +1，封顶 _max_count
    for (i = 0; i < _n_tables; i++) {
        idx = _table_index(khash, _tablesizes[i]);
        ... table[idx] 对应 4-bit/8-bit 位段 +1（= _max_count 时停增）;
    }
}
get_count(khash) {                        // 取所有表的最小计数
    min_count = _max_count;
    for (i = 0; i < _n_tables; i++)
        min_count = min(min_count, table[i] 对应位段);
    return min_count;
}
```

- 每张表大小取**互不相同的大素数**（`_tablesizes`），减少多哈希碰撞关联；
  `_table_index`/`_mask`/`_shift` 由哈希值按表大小派生（位段定位）。
- 表数/表大小按内存预算估算：`n_tables = log(2) * mem_cap / num_kmers`，
  表大小 = `mem_cap / n_tables`；假阳性率
  `fp_rate = (1 - exp(-num_kmers/ht_size))^n_tables`（`khmer_args.py`）。
- 计数封顶：Byte 255、Nibble 15；`bigcount` 扩展可选（超出后单独存储，
  `set_use_bigcount`）。
- 并发：每张表一个 mutex（`MutexGuard`），`add` 原子更新 occupied/unique
  计数（`__sync_add_and_fetch`）。

### 3.2 哈希与 k-mer 遍历

- `kmer_hash.hh`：k-mer 2-bit 编码 + murmur64 哈希（`hash_dna`，oxli 新实现；
  旧 `_hash_cyclic` 为循环哈希）。默认对正/反链**分别哈希**（`hash_dna_top_strand`
  / `hash_dna_bottom_strand`），由 `KmerHashIterator` 逐窗口滚动。
- `consume`：把 read 全部 k-mer 哈希逐个 `add`；返回新 k-mer 数。

### 3.3 存储变体

| 存储 | 密度 | 用途 |
| :--- | :--- | :--- |
| `BitStorage` | 1 bit | Nodegraph 存在性（Bloom 风格，OR 可合并） |
| `NibbleStorage` | 4 bit（0–15） | 低动态范围计数 |
| `ByteStorage` | 8 bit（0–255） | 默认 Countgraph；bigcount 扩展 |
| `QFStorage` | Counting Quotient Filter | CHANGELOG 新项（缓存局部性更好） |

## 4. diginorm 判定细节

`Hashtable::median_at_least(s, cutoff)`（`hashtable.cc`）是 diginorm 的优化核心
——不排序求全 median，而是**数 read 中 ≥cutoff 的 k-mer 个数是否过半**：

```cpp
min_req = 0.5 + (s.size() - _ksize + 1) / 2;   // ceil(半数 k-mer)
// 第一遍：先累加 min_req 个 k-mer 的计数检查
for (i = 0; i < min_req; ++i)
    if (get_count(kmer) >= cutoff) ++num_cutoff_kmers;
if (num_cutoff_kmers >= min_req) return true;  // 提前成功
// 第二遍：继续数，过半即返回 true
while (kmers 未结束)
    if (get_count(kmer) >= cutoff && ++num_cutoff_kmers >= min_req) return true;
return false;
```

`get_median_count`（完整 median，报告/分析用）才排序取中位（下中位，
`counts[size/2]`）并附带均值/标准差。

## 5. 与 anchr / bbnorm / fairy 的关系

- **悬空引用补齐**：`fq-trim-replace.md` 早已承诺本文档（Count-Min Sketch +
  在线 diginorm 源码分析），本次补上。
- **fq norm 主参考仍是 bbnorm**（BBTools，逐字节 golden 对照）；khmer 的
  diginorm 是"在线单遍、顺序相关"路线的代表——`fq-trim-replace.md` 明确
  排除该路线（单遍在线会顺序相关），改用 bbnorm 的内存计数表语义。
- 与 [fairy.md](fairy.md) 对比：khmer 用**全量 k-mer + 近似计数**，fairy 用
  **FracMinHash 稀疏采样**；两者都是"k-mer 采样/计数"路线，对应 pgr/fq norm
  大数据量方案调研的两种参考。

## 6. 对 anchr 的启示

- **多表 Count-Min Sketch 是"内存可控 + 低估偏差"的经典计数方案**：若将来
  `fq norm`/`ec-kmer` 需要近似计数（如大基因组 k-mer 表放不进内存），
  可直接借鉴 `add 全表同增 / get_count 取 min` 与素数表大小选择。
- **`median_at_least` 的过半提前返回**是避免排序的实用优化，Rust 移植时
  可直接照搬（当前 anchr 的 k-mer 计数是否全排序可对照检查）。
- **批保留语义（双端共进退）**对重复区/低覆盖区保留有明确价值，可作为
  `fq norm` 选项设计的参考。
