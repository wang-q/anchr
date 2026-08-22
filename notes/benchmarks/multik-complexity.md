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

**尝试后撤销：滚动窗口位置 hint（gallop）**：曾给 `get_count_canonical`
加 "上一窗口 row + 指数搜索" 的变体（canonical k-mer 排序位置聚簇的
假设），G37 反而 6.5s → 16.4s、MG1655 2:06 → >4.5 min。原因是 canonical
翻转让相邻窗口的排序位置跳跃，hint 命中率低，未命中的 gallop 比桶内
二分多 O(log dist) 步。教训：**该表上的滚动查询不应假设排序位置局部性**
（`prefix_index` 桶内二分已是近最优；进一步需批量查询接口而非启发式 hint）。

**当前热点（2026-08-23，G37 全流程）**：supermer 计数 ~19%
（emit_span + build_impl）、radix_sort ~17%（含 unitig 表
`build_direct_slices` 每轮重建）、`locate` ~13.5%、`probe_stats` ~7.2%
（每 unitig 全窗口计数 + 排序取 median/分位）、count_in/out ~10%。

**剩余优化方向（按收益排序）**：
1. **计数复用**仍是最大头（supermer + radix 共 ~36%）：reads 表按 k
   递增增量计数，或 unitig 表（`build_direct_slices`）在 unitigs 未变时
   复用——实现复杂、需保持字节级确定性；
2. **probe_stats 查表**（MG1655 ~21%，其中查表为主）：需批量查询接口
   或对 repeat 表做"unitig 序列一次编码 + 整段查表"（滚动窗口逐窗
   二分是常数但量大的部分）；
3. **remove_unsupported**（~3.7%）与 split_by_bridge（~2%）已接近
   单窗口成本下限，进一步需批量查询接口。
