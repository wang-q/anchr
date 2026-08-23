# `asm multik` 复杂度验证：前期小 k 是否"抹除"后续计算（2026-08-14）

> 验证猜想："前期小 k 处理简单区（unitig 压实）、大 k 专注复杂区，前期
> 抹除部分计算复杂度"（metaMDBG 架构的动机）。release build，
> G37 真实数据（`Q25L60X40P000/pe.cor.fa`：155,148 条 150 bp 纠错 reads，
> 40×，参考 580,076 bp）。

## 每轮分解（`ANCHR_MULTIK_TIMING=1`，auto k = 21,41,61,81,101,121）

| 轮 | unitigs | bp | edges | count | graph | total |
|---|---:|---:|---:|---:|---:|---:|
| pass 0 (k=21) | 1345 | 598,400 | — | — | — | ~0.7 s |
| k=41 | 529 | 582,080 | 346 | 0.205 s | 0.199 s | 0.404 s |
| k=61 | 412 | 573,883 | 28 | 0.243 s | 0.376 s | 0.619 s |
| k=81 | 397 | 571,410 | 14 | 0.330 s | 0.444 s | 0.774 s |
| k=101 | 396 | 571,390 | 12 | 0.264 s | 0.624 s | 0.888 s |
| **总计** | | | | | | **~3.25 s** |

## 对比：直接大 k 全量

| 方法 | 耗时 | 输出 |
|---|---:|---|
| `asm multik` auto（6 轮迭代） | 3.25 s | 571,370 bp / 最长 91,246 / N50 24,527 |
| `asm unitig` k=121（单轮全量） | **1.07 s** | 793,046 bp / 1878 unitigs / 最长 4,832 |

## 结论：猜想在图结构上成立，在耗时上**当前实现不成立**

**成立的部分**（图结构递减 = "前期压实"）：
* unitigs 1345 → 396（**-71%**，pass 0 到 k=41 骤减 60%）；
* edges 346 → 12（**-97%**）——小 k 压实后，大 k 阶段的图（unitig/边）确实
  大幅缩小，跨接验证/压实的对象变少。

**不成立的部分**（耗时）：
* graph 耗时**递增** 0.199 → 0.624 s——瓶颈是 `remove_unsupported`：
  O(unitig 序列总长 × k) 的逐窗口编码 + 查表，k 越大单窗口越贵；
* count 每轮全量（supermer 排序，~0.2-0.33 s 稳定，数据量固定）——没有
  复用 minimizer 提取，每轮重做；
* 结果：迭代总耗时 3.25 s > 直接大 k 单轮 1.07 s（但后者输出碎：最长
  4.8 kb vs 91 kb——迭代的质量优势不变）。

**为什么 metaMDBG 能"抹除"**：它的 minimizer 提取一次（每轮只滑窗，
O(minimizer 数) 与 k 无关），且图简化操作 **unitig 节点**（随轮次减少）。
我们的 `remove_unsupported` 是**序列级扫描**（O(总长×k)），unitig 减少的
节省被 k 增大的单窗口成本抵消。

## 优化方向（todo §4）

1. **计数复用**：每轮复用 minimizer/supermer 提取（metaMDBG 式），避免
   全量重排；或做 k 递增的增量计数；
2. **remove_unsupported 提速**：unitig 的 k-mer 集一次构建 + 每轮查表
   O(总长)，或利用 DFA 状态；
3. **轮数裁剪**：auto 6 轮可减（如 21,61,121 三轮），大步长短 unitig 已
   有"跳过验证"保护（设计 §4.5）。

## 2026-08-23 更新：profiling 与四项落地优化

> 基准：`benches/multik_benchmark.rs`（Lambda 20k reads, k 31..81, -p 4,
> criterion）；G37 MRX40P000 `--all-masters auto -p 8`（perf cycles）；
> MG1655 MRX40P000 同参（wall/RSS）。

**profiling 修正了旧结论**：当前瓶颈**不是** `remove_unsupported`
（仅 ~3.7%）——它已是 `RollCanon` 滚动窗口 + `get_count_canonical`
（无 canonical 重算）。真正的旧热点是 **DFA `count_in`/`count_out` 的
`find_row` 每次对扩展 k-mer 做完整 canonical（pgr `Kmer::canonical()`
O(k) rc 重建 + to_bytes），占全流程 ~13.6% CPU**（8 个 pass0 累积）。

**落地优化（输出与基线逐字节一致，443 测试全绿、L1/L2 门禁通过）**：

1. **dfa 双窗口 canonical**：`count_in`/`count_out` 维护 km 的 rc 在
   锁步（count_in 扩展 = fw push_left + rc push_right，count_out 反之），
   扩展的 canonical 形式一次字节比较；新增
   `RefineTable::find_row_canonical` 跳过 canonical 重算（旧 `find_row`
   删除）。这是最大单项（消除 canonical ~13.6%）。
2. **link 验证短路**：round 里 bridge k-mer 查表改用 `view.is_solid`
   （先 canonical 化一次，reads 表命中即短路，跳过 unitig 表二次查询）。
3. **progressive_filter 度数重算**：O(E) 度数只在删除后重算；无删除的
   cutoff 爬升迭代（约 25 次中的多数）跳过。
4. **probe_stats TEMP DEBUG 条件化**：junction-end run dump 的窗口收集
   移到 `ANCHR_MULTIK_DEBUG` 下（08-20 嵌合调查残留，普通路径零开销）。

**量化**：

| 基准 | 优化前 | 优化后 |
| :--- | ---: | ---: |
| Lambda criterion（ms） | 645.5 | **568.6（-11.4%）** |
| G37 全流程 CPU cycles | 197.2G | **181.6G（-7.9%）** |
| G37 wall（-p 8，并行瓶颈） | ~6.4 s | ~6.5 s（持平） |
| MG1655 单组 wall（-p 16）/ RSS | — | 2:06 / 13.1 GB |

**第二批（同日追加，selection）**：

5. **probe_stats / internal_repeat_bridge_split 的 median 与 95 分位改
   selection**：原对每个 unitig 的全窗口 counts Vec 做全排序（O(L log L)）
   只为取中位数/分位，换 `select_nth_unstable`（O(L)）；`internal_`
   `repeat_bridge_split` 的 median 在 clone 上做（原窗口顺序还要用于
   run 扫描）。MG1655 大 unitig 场景理论收益最大，实测 G37 CPU
   -1.8%、MG1655 wall 持平（该场景瓶颈是 probe_stats 的查表而非排序）。
6. **probe_stats 批量查询（MG1655 2.4×，本轮最大收益）**：窗口 k-mer
   一次提取（canonical 31-mer → big-endian u64 + flat pos）→ 全局排序 →
   与 reads 31-mer 表**一次线性归并**（`RefineTable::bulk_counts_u64`，
   O(L+U) 代替 L×log(U) 次桶内二分）→ 按 flat pos 还原 counts 分段统计。
   自适应阈值：表 >2M unique 且窗口 >100k 才走批量（小表二分更便宜，
   G37 ~1M keys 批量反而变慢，无阈值时 G37 CPU +10%）。
   **MG1655 单组 wall 127 s → 53 s**（locate 占比 23.7% → 3.4%），输出
   逐字节一致；G37 走逐窗路径不变（6.4 s）。
7. **split_by_bridge 批量（60-mer probe 表，MG1655 53 s → 48 s）**：同一
   模式延伸到 60-mer（probe_half=30）——窗口 canonical 60-mer 补 0 成
   u128 排序，与表一次线性归并（`RefineTable::bulk_counts`，key_bytes
   ≤ 16 即 k ≤ 64）；100-mer final probe（25 字节）与 G37 小表走逐窗
   fallback。切分逻辑提取为 `split_unitig` 供两路径共用。输出逐字节
   一致。

**尝试后撤销：remove_unsupported 批量**：曾给 `remove_unsupported`
（SumView 双表，k ≤ 64）同样加"提取+排序+bulk_solid"路径，MG1655 反而
慢 ~3 s（48 → 50-53 s）。原因：它的逐窗 `is_solid` 已有 **reads 表短路**
（大多数窗口一次查表即 true）且 chimeric unitig 有**提前 break**
（missing 超限即停），批量要全量提取+排序且失去提前退出。教训：批量
归并只对"每窗口都必须查到 count"的扫描（probe_stats 的 median/分位、
split_by_bridge 的 cut 判定）划算；带短路/提前退出的逐窗查询不要批。

**尝试后撤销：滚动窗口位置 hint（gallop）**：曾给 `get_count_canonical`
加 "上一窗口 row + 指数搜索" 的变体（canonical k-mer 排序位置聚簇的
假设），G37 反而 6.5s → 16.4s、MG1655 2:06 → >4.5 min。原因是 canonical
翻转让相邻窗口的排序位置跳跃，hint 命中率低，未命中的 gallop 比桶内
二分多 O(log dist) 步。教训：**该表上的滚动查询不应假设排序位置局部性**
（`prefix_index` 桶内二分已是近最优；进一步需批量查询接口而非启发式 hint）。

**当前热点（2026-08-23 批量后，MG1655 单组）**：批量排序 quicksort
~9.9%、remove_unsupported ~9.3%（SumView 双表未批量）、
probe_stats 提取+分段统计 ~13%、radix_sort ~11%（计数）、locate 仅
~3.4%（批量查询已消化）。G37 全流程：
supermer 计数 ~19%
（emit_span + build_impl）、radix_sort ~17%（含 unitig 表
`build_direct_slices` 每轮重建）、`locate` ~13.5%、`probe_stats` ~7.2%
（每 unitig 全窗口计数 + 排序取 median/分位）、count_in/out ~10%。

**剩余优化方向（按收益排序）**：
1. **计数复用**仍是最大头（supermer + radix 共 ~36%）：reads 表按 k
   递增增量计数，或 unitig 表（`build_direct_slices`）在 unitigs 未变时
   复用——实现复杂、需保持字节级确定性；
2. **internal_repeat_bridge_split 批量**（查 repeat 表，与 probe_stats
   同模式，可复用 bulk_counts_u64；MG1655 占比小，收益待测）；
3. **批量排序 radix 化**（~9.9%）：`(u64/u128, u32)` 的 quicksort 换
   radix/LSD 排序（pgr 的字节 radix 可复用）。

## 2026-08-23 补充：benchmarks 文档对照的启发

重读 `unitig-bench.md` / `mg1655-process-compare.md` 后修正的方向判断：

* **内存是比 CPU 更实的短板**（`unitig-bench.md`）：anchr unitig 的 RSS
  是 bcalm 的 1.7×、Bifrost 的 9-33×（Bifrost 28 MB vs anchr 909 MB，
  紧凑 minimizer 索引）；multik 的峰值（G37 1.9 GB、MG1655 13 GB）同理，
  来源是 reads 全量缓冲 + 多计数表 + unitig 表每轮重建。之前只盯 CPU，
  内存优化（流式/2-bit 缓冲、表生命周期、unitig 表复用）未做。
* **成功的优化模式是数据结构预筛，不是搜索启发式**（
  `mg1655-process-compare.md` olc 修复：O(n²×L) → 31-mer 种子索引预筛，
  数小时 → 3m15s）。滚动窗口位置 hint（gallop）失败正因违反此规律；
  probe_stats 的正确方向是**批量查询**（窗口 k-mer 一次提取 + 排序 +
  与 reads 表归并，O(L+unique) 代替 L×log(unique) 次二分）。
* **单核无优势、速度靠并行**（`unitig-bench.md` 单线程对拍）：wall 的
  进一步压缩靠并行扩展而非单点算法；长 k（99/127+）Kmer 操作更贵，
  dfa 双窗口优化的收益随 k 增大（MG1655 的 160/192 主 K 是目标场景）。
* **anchr 侧已近极限、计数本体在 pgr**（`unitig-bench.md` 2026-08-14
  结论）：supermer ~19% + radix ~17% 的优化需要 pgr 侧推进或架构级
  minimizer 复用；anchr 内能做的是减少查询次数与内存。

## 2026-08-23 晚：轻量内存打点 + 两项减峰（替换 heaptrack）

heaptrack 解析阶段（`heaptrack_inter`）三度 OOM（anon RSS 76–88 GB，
dmesg 21:59/22:04/22:16）——是 profiler 本身而非 anchr（k31 实测峰值
仅 3.1 GB）。改用临时进程内打点（读 `/proc/self/status` 的 VmRSS/VmHWM，
按阶段打印 rss/peak，覆盖单/多 master 全阶段）定位峰值阶段；该打点
仅为本次调查所用，提交前已移除（正式调试开关仍为既有的
`ANCHR_MULTIK_TIMING`/`ANCHR_SM_TIMING`）。实测输出逐字节不变。

两项减峰（均实测输出逐字节一致）：

1. **assemble_one（单 master）final probe 先建**：k=100 表建表瞬时
   开销最大（MG1655 k31 建表 transient ≈ 2.1 GB），改在 live set 最小
   时最先建（final→probe→repeat，原先 probe→final→repeat）。MG1655
   k31 峰值 3438 → 3088 MiB（`/usr/bin/time` 3,520,644 → 3,162,876
   kB），-10%。
2. **all-masters `BUILD_WINDOW` 3→2**：G37 峰值 2.0 → 1.8 GB（smoke
   实测）；MG1655 峰值不变（13.1 GB）。`BUILD_WINDOW=1` 亦无进一步
   收益（13.67 vs 13.76 GB）——MG1655 峰值不在 builder 前瞻窗口。

**MG1655 all-masters 峰值阶段定位（临时打点实测）**：k=81 pass0 后 rss
跳到 9.1 GB、k=101 pass0 后 10.3 GB、k=121 pass0/rounds 时峰值 13.44
GB——即中段 k（81–128）的 reads 表建表瞬时 + 10 条 chain 每轮各自的
unitig 表（`build_direct_slices`，每张 ~175–300 MB）并发合计；-p 8 与
-p 16 峰值相同，wall 均 ~48 s，输出 `90a243…` 与改动前逐字节一致。
L3 门禁默认 2 组并发 ≈ 2×13 GB，内存紧张时 `L3_JOBS=1` 串行。

**尝试后撤销：per-chain unitig 计数串行化**：给 `Master::round`/`cut`
的 `build_direct_slices` 加共享 `Mutex<()>`（10 条 chain 同一时刻只允许
一张 unitig 表在建）。MG1655 all-masters：峰值 13.1 → 11.3 GB
（-1.8 GB），但 wall 47.9 → 125.3 s（+77 s，串行化后每轮 10 次建表
排队，且等待链的其余轮内工作也被阻塞）。-14% 峰值换 +160% wall 不值，
回退（输出全程逐字节一致 `90a243…`）。

## 2026-08-23 深夜：gz/大输入回归（默认 supermer 路径 + 峰值内存）

质量门控统一后（FASTQ 走质量门控 supermer，pgr `d408920`）的 gz/大输入
回归，全部通过（峰值均在 L2 软上限 20 GB 以内）：

- **gz 等价性**：`MRX40P000/pe.cor.fa` gzip 后 multik auto → 输出与 L1
  golden 字节一致 `f566e894…`，峰值 1.92 GB（6.1 s）；
- **L2 全链（multik→olc→extend）**：G37 2890/37655/5951452、MG1655
  8786/40990/46239657，final 34/275 条，与基线完全一致，0 警告；峰值
  1.9 / 12.6 GB；
- **G37 全量 gz FASTA**（`2_illumina/merge/pe.cor.fa.gz`）multik auto：
  20.2 s / 峰值 5.9 GB（单组口径 N50 9.6k）；
- **G37 原始 FASTQ gz**（R1+R2，未 merge，k=31,51,81）：11.4 s / 峰值
  2.7 GB，2830 unitigs，两遍运行输出逐字节一致（`8df5e470…`）。

结论：gz 解压 + 质量门控 supermer + multik 全链无回归；原始 FASTQ（未
merge）碎片多属预期，流程主输入仍是纠错后 `pe.cor.fa`。

## 2026-08-24：批量排序 radix 化（落地）+ internal_repeat_bridge_split 批量（撤销）

**落地：批量排序 radix 化**。probe_stats（31-mer，u64）与 split_by_bridge
（60-mer，u128）批量路径的 quicksort（`Vec<(u64/u128, u32)>::sort_unstable`，
MG1655 ~10% CPU）换 pgr MSD radix：提取改为"打包键字节 + u32 payload"，
`radix_sort_bytes_par` 排序，`bulk_counts_u64`/`bulk_counts` 合并为通用的
`bulk_counts_sorted(&[u8], &[u32])`（按 `table.key_bytes()` 字节序线性归并）。
MG1655 all-masters（-p8）：wall **48.3 → 46.1 s（-4.5%）**，输出逐字节
一致 `90a243…`；L2 全链门禁基线一致（0 警告，峰值 1.9/13.1 GB）。

**尝试后撤销：internal_repeat_bridge_split 批量**。给逐窗 `get_count_canonical`
加 probe_stats 同款批量路径（u64 提取 + sort + bulk_counts_u64），MG1655
wall 持平（48.3 → 48.8 s，噪声内）、峰值略降（13.76 → 13.34 GB，3%），
收益不足，回退（该函数占比本来就小，符合 todo 预判）。

## 2026-08-24：supermer 建表内存压缩（pgr 1.7）端到端 A/B

pgr `cbcd691` 把 supermer 两段计数改"分批打包/展开 + 块级去重 + 归并"
（设计稿 `~/Scripts/pgr/notes/design/supermer-memory.md`）。anchr 端到端
验证（MG1655 all-masters -p8，release）：

| 指标 | 改前 | 改后 |
| :--- | ---: | ---: |
| 峰值 RSS | 13.1–13.8 GB | **10.1 GiB（10,568,500 kB，-23%）** |
| wall | ~46–49 s | 46.3 s（持平） |
| 输出 | — | 逐字节一致 `90a243…` |

L2 门禁：MG1655 multik 峰值 12.6 → 10.0 GB、G37 1.9 → 1.7 GB，count/
N50/Total 与基线一致，0 警告。收益超出 pgr lib 预测（-20% → 端到端
-23%，wall 无劣化）。L3 全链（三数据集，2026-08-24，`/tmp/asm-gate-full-17`）：
G37 10/579008/121382/0、MG1655 91/4617679/112557/0、DH5alpha
105/4496026/99473/0——与 `asm_gate.md` 基线逐项一致，**均 0 mis**。

剩余降峰值方向（未做）：限并发建表数（如 2–3 张，需自写信号量，收益
待测）；pgr 侧压缩 `build_direct_slices` 的 merge+radix 双份缓冲瞬时
（超出 anchr 范围）。
