# pgr: 上游基础库与基础设施参考

> 整理于 2026-08-23，分析 `~/Scripts/pgr`（v0.5.0）源码，聚焦 anchr 依赖的
> 基础设施。pgr 侧对 anchr 的盘点见
> `~/Scripts/pgr/notes/references/anchr.md`（2026-08-12 工具链盘点与边界划分）；
> 本文是反向的"下游看上游"，补上 references 目录缺失的 pgr 总结。

## 1. 简介与依赖方式

`pgr`（**P**ractical **G**enome **R**efiner）是泛用基因组数据处理工具集：
格式 I/O（FASTA/FASTQ/2bit、AXT/PSL/Chain/Net/MAF/GFF）、比对/索引/遮蔽、
pangenome（PAF 图）、距离计算、绘图等。定位是"通用原语工具集"，**不做染色体
组装流程编排**（那是 anchr 的职责）。

anchr 以三种方式依赖 pgr：

1. **crate 依赖（基础层）**：`pgr = { git, rev = "cbcd691..." }` 锁定
   （[Cargo.toml](../../Cargo.toml)），格式 I/O、Phred、k-mer、PAF、io/ds/loc/sys
   等基础设施直接 `use pgr::libs::*`；
2. **外部命令（流程胶水）**：`pgr fa split/range`、`pgr kmer hist` 等仍在模板
   流程中被调用（见 [project-understanding.md](../project-understanding.md) §7.1）；
3. **本地 patch（开发）**：`.cargo/config.toml` 用
   `[patch."https://github.com/wang-q/pgr"] pgr = { path = "../pgr" }` 覆盖为
   本地目录（该文件被 gitignore，不随发布）。

**rev 漂移风险**：pgr 基础 API 演进时 anchr 需显式 bump rev 并重跑
`scripts/verify-migrate.sh`；本地 patch 掩盖"发布版与本地版"差异，发布前需确认
patch 未影响构建（project-understanding §8 风险 1）。

## 2. 目录结构总览

```
~/Scripts/pgr/
├── src/pgr.rs          # CLI 入口（clap 注册全部子命令）
├── src/lib.rs          # 库入口，导出 libs 与少量根级再导出
├── src/cmd_pgr/        # 命令壳（薄）：fa/fq/fas/2bit/gff/axt/chain/net/maf/
│                       #   paf/psl/lav/ms/dist/sd/rept/kmer/runlist/pl/plot/
│                       #   align/pgi/pbit
├── src/libs/           # 基础设施（复杂逻辑归宿）
│   ├── fmt/            #   格式 I/O：fa/fas/fq/axt/maf/psl/lav/twobit/vcf/seq
│   ├── fq/             #   qual（Phred）/ pairs（PairReader）
│   ├── kmer/           #   canonical k-mer 表 / key / count / supermer ...
│   ├── paf/            #   解析 / record / parser / graph / index
│   ├── ds/             #   IntSpan / Range / Dsu / BitMap / radix_sort ...
│   ├── loc.rs          #   .loc 索引（FASTA/FASTQ 随机访问）
│   ├── bgzf/           #   自研 BGZF/gzip：reader/writer/index
│   ├── io.rs           #   reader/writer/read_lines/read_sizes/read_names ...
│   ├── par.rs          #   并行原语（ordered_map/par_run_pairs ...）
│   ├── sys.rs          #   内存/CPU 资源（parse_mem_size/mem_cap ...）
│   ├── nt.rs           #   IUPAC 核酸编码、rev_comp、NT_COMP
│   └── ...             #   chain/poa/alignment/pgi/pbit/sd/plot/ms/runlist ...
├── docs/               # 用户文档（英文），docs/formats/ 为格式规范
└── notes/              # 开发者笔记（中文），notes/design/ 含关键设计稿
```

分层原则与 anchr 一致（见 pgr AGENTS.md）：复杂逻辑进 `libs/`，`cmd_pgr/` 只做
参数解析 → 调用 → 打印。

## 3. anchr 依赖的 pgr 基础设施清单

> 统计：`pgr::libs::*` 在 anchr 共 **173 处引用 / 54 个文件**（2026-08-23 快照）。
> 其中 **`kmer` 与 `ds::radix_sort` 是调用最密集的两条线**（装配/回帖/overlap/
> 归一化热路径，详见 §3.6），其次是 `fmt::seq`（几乎每个命令的序列读取）。
> 下表按模块给出关键 API 与 anchr 使用点，是本次分析的核心成果。

### 3.1 `fmt::seq` — FAFQ 顺序读取（最广泛）

kseq 风格自包含 FASTA/FASTQ 读取器（pgr 设计稿 `notes/design/seq-reader.md`）：

| 类型/函数 | 说明 |
| :--- | :--- |
| `SeqReader::new(infile)` | 打开读取器，`stdin`/gzip 均支持 |
| `SeqReader::from_reader(Box<dyn BufRead>)` | 包装任意缓冲读取器（如从 .loc 切出的 `Cursor`） |
| `read_record(&mut self, &mut SeqRecord) -> Result<bool>` | 读下一条；`Ok(false)` 为 EOF；`false` 表示非 FASTQ |
| `SeqRecord` | 复用缓冲区的记录；`name()/comment()/description()/sequence()/quality_scores()/is_fastq()` |

**关键语义**：自动检测 `>`/`@` 头；记录缓冲区跨读复用（不重复分配）；行扫描用
`memchr` 批量；`is_fastq()` 区分 FASTA/FASTQ。anchr 几乎所有序列读取都走它。

使用点：`cmd/fq/*`、`cmd/asm/*`、`libs/asm/*`、`libs/fq/*`、`libs/map.rs`、
`libs/olc/*`、`libs/qc/analyzer.rs`、`utils.rs`。

### 3.2 `fmt::fa` — FASTA 读写

| API | 说明 |
| :--- | :--- |
| `FastaRecord` | 记录类型（name/description/sequence） |
| `FastaWriter` / `writer(outfile)` | 写 FASTA（可换行 wrap） |
| `new_record` / `new_record_with_desc` | 构造记录 |
| `build_gzi_index(path)` | 为 BGZF FASTA 建 `.gzi` 块索引 |

使用点：`cmd/fq/to_fa.rs`（FASTQ→FASTA）。

### 3.3 `fmt::fq` — FASTQ 写/交错

| API | 说明 |
| :--- | :--- |
| `write_fq(w, name, seq, qual)` | 写一条 FASTQ |
| `write_fa` / `write_pair` / `interleave` | 写 FASTA / 写配对 / 交错双端 |

使用点：`libs/fq/trim_adapter.rs`、`libs/fq/split.rs`、`libs/fq/clump.rs`、
`libs/fq/norm.rs`（`write_fq` 输出）。

### 3.4 `fq::qual` — Phred 质量（留在 pgr 的边界层）

| API | 说明 |
| :--- | :--- |
| `detect_quality_base(&[SeqRecord]) -> u8` | 自动检测 +33/+64（BBDuk flip-flop 启发式） |
| `to_phred(bases, quals) -> Vec<u8>` | ASCII-33 质量 → phred（非 ACGT 为 0，其余 ≥2） |
| `from_phred` | phred → ASCII 写出 |
| `base_to_number(b) -> Option<u8>` | A/C/G/T 到 2-bit 码 |

使用点：`libs/fq/merge.rs`、`libs/fq/trim.rs`、`libs/asm/table.rs`、
`libs/asm/refine.rs`、`libs/asm/assemble/mod.rs`、`cmd/fq/qc.rs`。

### 3.5 `fq::pairs` — PairReader（留在 pgr 的边界层）

`PairReader::new(&[String])`：单交错文件或双文件（R1, R2）；迭代产出
`Result<(SeqRecord, Option<SeqRecord>)>`；owned + `Send`，可喂并行管线。

使用点：`libs/fq/norm.rs`（bbnorm 归一化）。

### 3.6 `kmer` — canonical k-mer（anchr 调用最多的基础设施）

这是 anchr 与 pgr 交互最密集的模块：**组装热路径（`asm`）、回帖（`map`）、
overlap（`olc`）、归一化（`fq norm`）全部建立在 pgr 的 k-mer 表之上**。设计稿
`~/Scripts/pgr/notes/design/kmer.md`。

#### 3.6.1 `key::Kmer` — FastK 兼容的 2-bit 值类型

`Kmer` 是**固定大小数组**（`[u8; 64]`，`MAX_K = 256`，无堆分配），表示
`key_bytes = ceil(k/4)` 个有效字节的 FastK 打包键：

- **编码布局**（与 FastK `count.c`/`libfastk.c` 一致）：每碱基 2 bit
  （A=0/C=1/G=2/T=3），字节序 5'→3'，**每字节内 5' 端碱基占高 2 bit**；
- **canonical 定义**：正向键与其反向互补的**字节序**取较小者
  （`to_bytes() <= rc.to_bytes()`，与 FastK 同代表）；
- `Ord` 按 `to_bytes()` 比较 → 表内键**升序**即字节序升序，可用二分查找。

| API | 说明 |
| :--- | :--- |
| `new(k)` / `k()` / `key_bytes()` | 构造 / 长度 / `(k+3)>>2` 编码字节数 |
| `from_bases(seq, k) -> Option<Kmer>` | 编码前 k 碱基（含 N 返回 None，case 不敏感） |
| `to_bytes() -> &[u8]` / `from_bytes(k, bytes)` | 打包字节视图 / 反构 |
| `to_u128() -> u128` | 2k 有效位大端整数（k≤64 场景） |
| `base_at(i)` / `byte_at(i)` | 第 i 碱基 2-bit 码（5' 起）/ 第 i 字节 |
| `push_right(base)` / `push_left(base)` | **滑动窗口**：右移/左移一格（FastK rolling 语义，热路径） |
| `rc()` / `canonical()` | 反向互补 / canonical 代表 |
| `MAX_K`（=256） | 最大 k；`new(0)`/`new(>256)` 报错 |

#### 3.6.2 `canonical_keys(seq, k, emit)` — 窗口滚动枚举

`emit(position, &Kmer)` 对每个 N-free k-mer 窗口产出 canonical 键：

- **N 处断开**：窗口含 N 跳过，两侧片段独立枚举（FastK 在 gap 处拆分）；
- **rolling canonical pair 优化**：正向键在 3' 端推进、rc 键在 5' 端推进，
  每窗只需**一次字节比较**选 canonical，免去逐窗重建 rc；
- `k > MAX_K` 时直接返回空。

#### 3.6.3 `KmerTable` 与 `count` — 排序计数表

`KmerTable`：`{ k, keys: Vec<u8>, counts: Vec<u32> }`，FastK byte 布局，
**升序且去重**，`keys` 每 `key_bytes` 字节一条，`counts` 并行。辅助
`key_at(i)` / `key_bytes()`。

`count` 子模块（FastK `-p` 语义，`.pkt` 缓存）：

| API | 说明 |
| :--- | :--- |
| `build_table(seqs, k) -> KmerTable` | 并行收集 packed 字节 → `count_keys` |
| `count_keys(keys, k) -> KmerTable` | 对原始键列表（含重复）排序 + 归并计数（`radix_sort_bytes_par`） |
| `save` / `load` / `k_of` | `.pkt` 缓存：`PKTT` magic + bincode 头（24B）+ 逐条 packed 键 + `u32` 计数；`load` 校验 magic/版本/k 匹配/长度 |
| `KmerTable` | 计数表类型 |

#### 3.6.4 其余子模块（服务 pgr `kmer` 命令族）

`hist`（直方图 + 基因组大小估计）、`khist`（峰检测/call_peaks）、`gc`
（GC 矩阵/峰值）、`genomescope`（负二项拟合）、`nbinom`、`profile`
（FastK 式每窗 profile）、`supermer`/`syncmer`、`qcheck`/`quality`（质量表）、
`extract`（重复区间写 rg）。这些**服务 pgr 自身的 `kmer hist/gc/gsize/table`
等命令**；anchr 目前仅经流程中的外部命令 `pgr kmer hist` 间接使用，未直接
`use`（分工见 §5）。

#### 3.6.5 anchr 对 kmer 的调用模式（分文件实测）

| anchr 文件 | 用到的 pgr kmer API | 用途 |
| :--- | :--- | :--- |
| `libs/asm/table.rs`（**核心**） | `key::Kmer`、`kmer::KmerTable`、`canonical_keys`、`ds::radix_sort` | `RefineTable` 直接**包装 pgr 的 `KmerTable`**：用 `canonical_keys` 收 packed 字节、radix sort 建表；`pub(crate) struct Kmer(key::Kmer)` 薄封装，`base_at` 按 3' 端索引（兼容旧 tadpole 语义）；自研 FNV-1a hasher 与 `REVCOMP_BYTE[256]` 快速 rc（仅 `k%4==0` 时字节对称成立） |
| `libs/asm/refine.rs` | `key` | read 级图精修的 k-mer 窗口 |
| `libs/asm/assemble/contig.rs` / `unitig.rs` | `key::Kmer` | 种子 + 贪婪延伸 / DFA 走步的滚动窗口 |
| `libs/asm/extend.rs` | `key::Kmer` | 跨 contig 延伸护栏：`push_right`/`push_left` 双向滚动、`MAX_K` 校验 |
| `libs/asm/multik/*` | `key::Kmer`、`MAX_K` | 多 k 迭代（schedule/master/bridge）；`rollcanon` 与 `Kmer::canonical` 一致性测试 |
| `libs/fq/norm.rs` | `canonical_keys`、`count::count_keys`、`KmerTable`、`key::Kmer` | bbnorm：每桶 `canonical_keys` → `count::count_keys` 建表 → **自行 `serialize_table`/`load_table` 持久化**（`keys`+`counts` 自编码，未用 `count::save`） |
| `libs/map.rs` | `canonical_keys`、`key::Kmer`、`ds::radix_sort` | perfect-mode 回帖：canonical 种子索引（radix sort）+ `Kmer::from_bases` 读种子 + `lower_bound`/`upper_bound` 二分 |
| `libs/olc/overlap.rs` | `canonical_keys`、`key::Kmer`、`ds::radix_sort` | unitig 精确 overlap：canonical 种子索引 + 二分 |

> 要点：anchr 只在"收 packed 字节 + 滚动窗口 + 排序"上依赖 pgr，**count 的
> 归并、表的二分、种子枚举等高层逻辑由 anchr 自己写**在 `libs/asm/table.rs`
> 等处以匹配组装语义（solid 阈值、桶前缀、FNV 哈希）。改动 pgr `key`/`count`
> 的字节布局或排序序会直接影响这些热路径，需先跑
> `scripts/asm-gate.sh smoke/single` 校验。


### 3.7 `nt` — 核酸编码/互补

| API | 说明 |
| :--- | :--- |
| `rev_comp(seq) -> Vec<u8>` | 反向互补（case 保留，`-`/`*` 等非 IUPAC 字节原样保留） |
| `NT_COMP[256]` | 互补查找表（未知字节返回 255） |
| `Nt` enum / `base_codes()` | IUPAC 编码 |

使用点：`libs/map.rs`、`libs/olc/*`、`libs/asm/*`（`rev_comp` 遍布嵌合护栏等
逻辑）、`libs/fq/merge.rs`。

### 3.8 `ds` — 数据结构

| API | 说明 |
| :--- | :--- |
| `Range` | 区间（`Range::from_str("chr:1-10")`、strand、`chr()/start()/end()`） |
| `IntSpan` | 整数区间集合（vendored 自外部 intspan crate，API 兼容可互换） |
| `Dsu` | 并查集 |
| `BitMap` | 位图 |
| `radix_sort::radix_sort_bytes(&mut keys, key_bytes, &mut buf)` | 字节基数排序 |

使用点：`cmd/fq/range.rs`（`Range`）、`libs/map.rs`、`libs/olc/overlap.rs`、
`libs/asm/table.rs`（`radix_sort_bytes` 是 K 表排序热路径）。`IntSpan`/`Dsu`/
`BitMap` 供 anchr 未来区间/图运算复用。

### 3.9 `paf` — PAF 解析/写出

| API | 说明 |
| :--- | :--- |
| `parser::parse_paf(reader)` | 流式解析 PAF |
| `record::PafRecord` / `record::write_paf_record` | 记录类型与写出 |

使用点：`cmd/asm/layout.rs`（`parse_paf`）、`cmd/asm/ovlp.rs`、`cmd/asm/olc.rs`
（`write_paf_record` 输出 overlap）、`cmd/asm/common.rs`。

### 3.10 `loc` — `.loc` 索引（随机访问）

FASTA/FASTQ 的 `name\tplain_offset\trecord_size` 索引（Ginkgo BioWorks 思路）：

| API | 说明 |
| :--- | :--- |
| `open_indexed(infile, force)` | FASTA 版：缺/过期/强制时自动建 `.loc`（stale 用 mtime 判断） |
| `open_fq_indexed(infile, force)` | FASTQ 版：pair name 归一（`/1`/`/2`）+ 同名 `#n` 去重；普通 gzip 不可 seek 会报错 |
| `query_fq_locs(&loc_of, name)` | 命中精确键 + 全部 `#n` 变体 |
| `read_offset(reader, offset, size)` | 读字节区间 |
| `fetch_record` / `fetch_range_seq` / `get_seq_loc` | 取整条 / 取区间序列 |
| `create_loc` / `create_fq_loc` / `load_loc` | 索引构建与装载 |
| `split_loc_file` / `merge_intervals` | 按字节切块 / 区间合并 |
| `normalize_pair_name` | 剥离 `/1` `/2` 后缀 |

使用点：`cmd/fq/range.rs`（`open_fq_indexed` + `query_fq_locs` + `read_offset` +
LRU 缓存 + BGZF `.gzi` 自动构建；是 anchr 侧对 loc/bgzf 最深的集成）。

### 3.11 `bgzf` — 自研 BGZF/gzip

| API | 说明 |
| :--- | :--- |
| `is_bgzf(path)` | 头部 18 字节检测（gzip magic + XLEN=6 + "BC" 子字段） |
| `GzReader` / `ParallelBgzfReader` | 顺序 / 并行 inflate 读取 |
| `BgzfWriter` / `ParallelBgzfWriter` | 写出 |
| `index::GziIndex` / `build_gzi_index` | `.gzi` 块索引（FASTA/FASTQ 随机访问所需） |

使用点：`cmd/fq/range.rs`（`build_gzi_index`）。`io::reader` 对 `.gz` 输入自动
按 BGZF 与否分派到 `ParallelBgzfReader`（BGZF）或 `GzReader`（普通 gzip）。

### 3.12 `io` — I/O 辅助

| API | 说明 |
| :--- | :--- |
| `reader(input)` | 打开缓冲读取器（`stdin`/文件，`.gz` 自动识别 BGZF）；目录输入前置报错 |
| `writer(output)` | 打开 `PgrWriter`（`stdout` 哨兵）；drop 时 best-effort flush，失败仅 stderr 告警不 panic |
| `read_lines` / `read_sizes` / `read_names` | 逐行 / `name<TAB>size` / 首列名集合 |
| `read_runlist(path)` | runlist JSON → `BTreeMap<String, IntSpan>`（替代旧 intspan crate） |
| `same_path(a, b)` | 判断同文件（canonicalize + dev/inode；不存在路径回退词法比较） |
| `absolute_path` / `get_basename` / `simplify_name` / `sanitize_filename` | 路径工具 |
| `read_replace_tsv` | 替换表 TSV |
| `LinesRef` | 借用式逐行迭代器（零分配） |

使用点：`cmd/fq/range.rs`（`same_path`、`pgr::writer`）、`cmd/args.rs`
（`ensure_outfile_distinct`）、各命令输出。

### 3.13 `par` — 并行原语

| API | 说明 |
| :--- | :--- |
| `ordered_map(inputs, workers, map, emit)` | 保序并行 map→emit，内存有界（channel 容量） |
| `spawn_writer_and_pool` | 写线程 + rayon 全局池配置 |
| `resolve_paths(infile, is_list)` | 单路径或 list 文件展开 |
| `load_entries` / `load_two_sets` | 并行加载条目（两集合） |
| `par_run_pairs` | 两集合笛卡尔并行，批量发送行 |

使用点：`cmd/asm/*`（`resolve_paths` 展开输入）、`libs/fq/norm.rs`、
`libs/fq/trim_adapter.rs`（`ordered_map` 并行清洗）。

### 3.14 `sys` — 系统资源

| API | 说明 |
| :--- | :--- |
| `parse_mem_size("2g"/"512m"/...)` | BBTools 风格 KMG 大小解析（二进制前缀） |
| `mem_cap(mem)` | 硬上限 = min(用户 cap, 物理内存 × 0.5)（物理未知则仅用 cap） |
| `physical_memory()` / `logical_cpus()` | 物理内存 / 逻辑核数 |

使用点：`cmd/fq/clump.rs`、`cmd/fq/norm.rs`（`parse_mem_size`）、
`libs/fq/clump.rs`、`libs/fq/norm.rs`（`mem_cap` 上限）、`cmd/args.rs`
（`parse_parallel_auto` 用 `logical_cpus`）。

> 呼应：anchr 项目 AGENTS.md 资源纪律"并发内存型任务不超机器内存 1/2"，
> 与 `sys::mem_cap` 的 0.5 系数同源。

### 3.15 根级再导出

`pgr::is_bgzf` / `pgr::reader` / `pgr::writer` / `pgr::read_lines` /
`pgr::read_sizes` / `pgr::reverse_range`（lib.rs 与 io.rs 顶层导出）。
anchr 直接 `use pgr::reader/writer/...` 即可。

### 3.16 anchr 当前未直接使用、但值得知道的设施

- `fmt::fas`（block FA）、`fmt::twobit`、`fmt::axt/maf/psl/lav/vcf`：比对/多序列
  格式 I/O，将来做流程后处理可用；
- `paf::graph` / `paf::index`：PAF 隐式图 / 索引（pangenome），anchr 的
  `overlap` 图暂用 petgraph 自建；
- `poa`：偏序比对（consensus）；`alignment`、`chain`、`sd`、`runlist`、
  `pgi`、`pbit`：比对/重复/分层覆盖/索引/压缩，属 pgr 业务，anchr 不搬
  （project-understanding §6.4）。

## 4. 关键语义要点与使用注意事项

1. **FAFQ 自动检测**：`SeqReader` 按首字符自动区分 FASTA/FASTQ，记录缓冲区
   复用，`memchr` 批量扫描（kseq 风格）。`is_fastq()` 判断记录类型。

2. **`.loc` 索引机制**：
   - 格式 `name\tplain_offset\trecord_size`（plain 偏移，非 virtual）；
   - `open_indexed` / `open_fq_indexed` 在索引缺失 / `force_update` / **stale**
     （输入 mtime 新于索引）时自动重建——编辑过 FASTA 后不手动删索引也会正确；
   - FASTQ 版：`/1`/`/2` 归一为 pair name；交错文件中同名记录追加 `#n` 后缀，
     `query_fq_locs` 同时返回精确键与全部变体（配对提取不会漏）。

3. **BGZF 与 `.gzi`**：
   - `is_bgzf` 读前 18 字节判断（gzip magic + `1f 8b 08 04` + XLEN=6 + `BC`）；
   - BGZF 支持 seek + `.gzi` 块索引，普通 gzip 不可 seek（`fq range` 对普通 gzip
     明确报错"only plain text and BGZF (.gz) files support range extraction"）；
   - `open_indexed`/`open_fq_indexed` 已内置 `ensure_gzi`（缺失/stale/
     `force_update` 判定与 `.loc` 同规则，pgr `aa63388`）；anchr `fq range`
     原先的手动 `build_gzi_index` 绕行已移除。

4. **Phred 检测启发式**：`detect_quality_base` 用 BBDuk flip-flop（质量隐含 Q>54
   翻到 +64、Q<-5 翻回 +33、读长 ≥200bp 强制 +33、两次翻转回退 +33），与 BBTools
   `stream/FASTQ.java` `testQuality` 一致。

5. **writer 语义**：`pgr::writer("stdout")` 哨兵；`PgrWriter` drop 时 flush 失败
   仅向 stderr 告警（不 panic，Broken pipe 友好）。

6. **zero-panic**：pgr 与 anchr 同守"任何畸形输入不 panic"，错误经 `anyhow`
   传播，返回非零退出码。

7. **内存纪律**：`sys::mem_cap` 硬上限为物理内存一半，`parse_mem_size` 支持
   `k/m/g/t`（二进制）与 `gb/gib` 后缀。anchr 大内存命令（`fq clump/norm`、
   `asm multik`）均经此约束。

8. **rev 漂移**：pgr API 变更后必须显式 bump `Cargo.toml` 的 rev 并重跑
   `scripts/verify-migrate.sh` 双轨核对；本地 patch 的 `../pgr` 可能掩盖漂移，
   发布/CI 前确认 patch 未生效。

9. **依赖对齐**：anchr 的外部 crate（clap/itertools/rayon/bstr/memchr/
   lru/env_logger/noodles-sam/serde_json/ureq 等；`which` 仅测试基础设施）
   版本与 pgr 对齐，避免行为差异（project-understanding §2.3）；已移除
   不再使用的 regex/lazy_static/petgraph/layout-rs/indexmap/cmd_lib/
   path-clean（2026-08-24）。

10. **k-mer 表语义与内存**：
    - `KmerTable` 是 FastK byte 布局（`(k+3)>>2` 字节/键，**升序去重** +
      `Vec<u32>` 计数，`Ord` 即字节序），anchr `libs/asm/table.rs` 直接包装它
      做 `RefineTable`，二分按 `to_bytes()` 比较（见 §3.6）；
    - 建表走 `canonical_keys` → packed 字节 → `radix_sort_bytes(_par)` → 归并
      计数；`count::save/load` 提供 `.pkt`（`PKTT` magic + bincode 头）缓存，
      `fq norm` 则用自编码的桶表持久化（未用 `count::save`）；
    - **内存教训**：`KmerTable` 在内存中占 `键数 × (key_bytes+4)` 字节，
      `asm multik` 曾因缓存多轮 K 表导致峰值 26.6 GB/进程；必须**随建随弃**，
      保持 ~5.7 GB/进程（见 [asm-multik.md](../design/asm-multik.md)）；
    - 改动 pgr `key` 布局/`radix_sort` 序会改变所有 anchored 表与二分的字节序，
      需先跑 `scripts/asm-gate.sh smoke/single` 校验（L1/L2 门禁）。

## 5. 与 anchr 的分工边界

| 层 | 内容 | 归属 |
| :--- | :--- | :--- |
| 基础层 | 格式 I/O（`fmt/`）、Phred（`fq::qual`）、`PairReader`、k-mer、PAF、io/ds/loc/sys/bgzf/par | **pgr** |
| 业务层 | `fq` 清洗/合并/纠错/归一/采样/分块、`asm` 组装（unitig/contig/OLC/map） | **anchr** |
| 命令壳 | `fq`/`asm` 的 clap 解析与执行 | **anchr** |
| 编排 | 模板渲染（`templates/`）、流水线顶层命令 | **anchr** |

原则（project-understanding §1.1 / §6.4 + pgr `notes/references/anchr.md`）：

- **不重复造基础层**：序列读取、Phred、k-mer、PAF、区间一律走 pgr；
- **不搬 pgr 业务**：比对/索引/遮蔽/绘图/距离等命令留在 pgr；
- **不搬 pgr 基准**：`benches/` 与 `notes/benchmarks/` 服务 pgr 剩余命令，留在 pgr；
- **边界例外**：`qual`/`pairs` 明确留在 pgr，anchr 一律 `pgr::libs::fq::qual/pairs`。

## 6. 相关文档索引

- pgr 侧盘点（对 anchr）：`~/Scripts/pgr/notes/references/anchr.md`
- pgr 侧待办清单（anchr 视角）：`../design/pgr-tasks.md`
- pgr 设计稿：`~/Scripts/pgr/notes/design/seq-reader.md`（FAFQ 读取器）、
  `kmer.md`（k-mer 表）、`runlist.md`（runlist/loc）
- pgr 格式规范：`~/Scripts/pgr/docs/formats/`（axt/chain/cigar/kmer/lav/net/psl/twobit）
- pgr 用户文档：`~/Scripts/pgr/docs/`（`fa.md`/`fq.md`/`paf.md`/`kmer.md`/`loc.md` 等）
- anchr 侧分工/依赖：`../project-understanding.md` §1.1/§2.3/§7
- anchr 迁移档案：`../design/fq-asm-migrate.md`
- anchr 遗留流程理解：`anchr-legacy-pipeline.md`（老手工流程，已废弃）
