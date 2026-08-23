# pgr 侧待办清单（anchr 视角）

> 目的：集中记录"anchr 需要 pgr 做/改/补"的全部事项——含待办、可选、
> 已完成（供追溯）、明确不做（避免重提）。事实来源为本仓库 notes
> （`asm-unitig.md` §12、`asm-multik.md`、`benchmarks/multik-complexity.md`、
> `todo.md`、`project-understanding.md` §8、`references/pgr.md`）与 pgr 仓库
> （`~/Scripts/pgr`，HEAD = `6a02584` = Cargo.toml 锁定 rev）。状态核对：
> 2026-08-24（结论：只剩 1.1 值得做且须先设计；1.4/1.6 挂起）。

## 0. 依赖与状态基线

- Cargo.toml 锁定 `pgr = { git, rev = "6a0258455de8153482614218ca31fd0d3b1799f7" }`
  （即 pgr 当前 HEAD）；本地开发经 `.cargo/config.toml`
  `[patch."https://github.com/wang-q/pgr"] pgr = { path = "../pgr" }` 覆盖。
- 分层边界：基础层（fmt/qual/pairs/kmer/paf/io/ds/loc/sys/bgzf/par）归 pgr，
  业务层（fq/asm 命令与算法）归 anchr；`qual`/`pairs` 明确留 pgr。
- pgr 外部命令仍在模板中使用（运行时依赖）：`fa size/range/filter`、
  `runlist convert/stat`、`kmer table/gsize/gc`、`fa n50`、`rept s-kmer`
  （`templates/1_repetitive.tera.sh`、`2_fastk.tera.sh`、`2_merge.tera.sh` 等）。

## 1. 待办（pgr 侧需要做的）

> **2026-08-24 结论**：pgr 侧值得动手的只有 **1.1**（性能大头，但复杂，
> 须先出设计/A/B，勿直接实现）；**1.4、1.6 挂起**（内存/接口优化，不影响
> anchr 功能）。anchr 当前功能完整、门禁全绿；这些均为锦上添花，等真实
> 宏基因组/长读数据或性能痛点出现再推亦可。

| # | 事项 | 类别 | 优先级 | 状态 | 引用 |
| --- | --- | --- | --- | --- | --- |
| 1.1 | 计数复用 / 按 k 增量计数 | 性能（multik 最大头） | P1 | 待办（唯一值得做；先设计/A/B） | multik-complexity.md；asm-multik.md §性能 |
| ~~1.2~~ | ~~supermer 质量门控~~ | 语义/性能 | — | ✅ 已完成（pgr `359629f`+`d408920`；anchr 已接入） | 见 §2 |
| ~~1.3~~ | ~~通用 `(key, u32)` 批量排序 API~~ | 性能 | — | ✅ 已解决（anchr 复用 pgr `radix_sort_bytes_par`，无需 pgr 新 API） | 见 §1.3 |
| 1.4 | 分块/迭代器式 count API（压缩建表瞬时） | 内存 | P2 | 挂起（`count_keys_chunks` 已接入；内存收益有限） | multik-complexity.md 2026-08-23 晚节 |
| ~~1.5~~ | ~~`.gzi` 索引生成封装~~ | I/O | — | ✅ 已完成（pgr `aa63388`） | 见 §2 |
| 1.6 | `KmerTable .pkt` 持久化与 norm 桶表对齐 | 接口 | P3 | 挂起（可选） | references/pgr.md §3.6.3/§3.6.5 |

### 1.1 计数复用 / 按 k 增量计数（P1）

- **背景**：`asm multik` 全流程 CPU 中 supermer ~19% + radix ~17%（合计 ~36%），
  且每个 k 都全量重排——reads 数据固定，k 递增，但 minimizer/supermer 提取
  每轮重做。metaMDBG 是"一次提取 minimizer、每轮只滑窗"，O(minimizer 数)
  与 k 无关。
- **方向**（需 pgr 侧架构级支持或 anchr 内计数复用）：
  a. reads 表按 k 递增的增量计数（复用上一 k 的 supermer/minimizer 提取）；
  b. unitig 表（`build_direct_slices`）在 unitigs 未变时复用。
- **约束**：必须保持字节级确定性（L1 smoke golden `f566e894…`）；实现复杂，
  需要先出设计再动。
- **建议路径（2026-08-24）**：先出设计（增量计数如何保持字节级一致）+
  小原型 A/B（如 k=31→41 增量 vs 全量），确认 lib 级收益能兑现到 multik
  **端到端**（历史教训：supermer lib -32% 未完全兑现到 anchr 全流程）后，
  再决定投入。勿直接开写。
- **引用**：`notes/benchmarks/multik-complexity.md` 2026-08-23 节（剩余优化
  方向 1）与 `notes/todo.md` §待验证。

### 1.2 supermer 质量门控（✅ 已完成）

**实现与修复**（pgr）：`359629f` 新增 `build_table_slices_qual*`（anchr
`min_prob` 滑窗语义：BBTools prob_error 表、f32 运算顺序、q 截断 127、N
处理均与 direct 路径一致）；`d408920` 修复接入测试发现的 qual 分段 bug
（段尾 `pack_run(seg_start, win_start + k - 1)`，并补交替有效/无效窗口
回归测试）。

**anchr 接入**（2026-08-23）：`RefineTable::build_supermer_qual_slices`/
`build_supermer_reads`；`asm unitig/contig` 与 multik FASTQ 改走质量门控
supermer（去 direct 回退）；Cargo.toml rev 升至 `d408920`。

**验证**：随机 (seq, phred) 对照 direct 逐字节一致（`table.rs`
`supermer_qual_matches_direct_counting`）；Lambda 20k FASTQ `asm unitig`
supermer vs `--no-supermer` 输出逐字节一致（`8461c998…`）；L1 smoke 字节
一致（FASTA 路径不受影响）。**转正评估（2026-08-23，`asm-unitig.md`
§12.4）**：G37 full FASTA k31/k99 supermer 全面占优（wall -29%/-17%）；
原始 FASTQ 字节一致但略慢（wall +12%、RSS +40%）；`--supermer` 转正为
默认计数器，`--no-supermer` 保留为逃生口。

- **引用**：`notes/design/asm-unitig.md` §12.1（暂缓触发条件 1 已满足）；
  `notes/todo.md`。

### 1.3 通用 `(key, u32)` 批量排序 API（P2）

- **结论（✅ 已解决，2026-08-24）**：anchr 侧直接复用 pgr 现有的
  `ds::radix_sort::radix_sort_bytes_par`——批量路径的提取改为"打包键字节
  + `u32` payload"（`(u64/u128, u32)` 对换成字节数组 + 位置数组），排序用
  pgr radix，`bulk_counts_u64`/`bulk_counts` 合并为 `bulk_counts_sorted`。
  MG1655 wall 48.3 → 46.1 s（-4.5%），输出逐字节一致；**pgr 无需新 API**。
- **引用**：`notes/benchmarks/multik-complexity.md` 2026-08-24 节。

### 1.4 分块/迭代器式 count API（压缩建表瞬时，P2）

- **与 1.1 的区别**：1.4 是**单次建表的内存**优化（一个 k、分块 keys 输入
  如何不拼整块直接计数），范围小、独立、可单独 A/B；1.1 是**多次建表之间
  的 CPU 复用**（不同 k 之间复用 minimizer/supermer 提取），范围大、须先
  设计。两者都在 pgr k-mer 计数区，但不是一个任务；1.4 可作 1.1 的
  "分块计数核心"地基，做 1.4 不等于做 1.1。
- **进度（2026-08-24）**：pgr `6a02584` 新增 `count_keys_chunks(chunks:
  Vec<Vec<u8>>, k)`（持有所有权，逐块 append 进合并缓冲）；anchr
  `build_direct_slices` 的合并循环移交 pgr（少 4 行，输出逐字节一致，
  MG1655 wall/峰值不变）。**但内部仍是单块 `Vec::append` 合并——峰值
  2n 不变，内存收益未达成**；真正的"免合并/迭代器式计数"仍未落地。
- **背景**：`build_direct_slices`（anchr `libs/asm/table.rs`）先并行产出
  per-chunk 键缓冲、再合并成单块 `keys` 交给 pgr `count_keys`——merge 双份
  缓冲 + radix 内部缓冲叠加，瞬时 ~2-3× 表大小；multik all-masters 10 条
  chain 并发建 unitig 表时是峰值组成部分（MG1655 峰值 13.1 GB，A/B 见下）。
- **方向**：pgr 提供"从分块/迭代器直接计数"的 API，避免调用方先合并全量
  键；或优化 `count_keys` 内部缓冲（单块连续缓冲 + 偏移表，FastK 同款，
  supermer stage-1 已做过同类改造）。
- **A/B 记录**：anchr 侧把 10 条 chain 的 unitig 计数串行化（共享 Mutex）可
  降峰值 13.1 → 11.3 GB，但 wall 47.9 → 125.3 s，不值，已回退——根因仍在
  建表瞬时本身，属 pgr 侧（或 anchr 侧 merge 步骤）优化。
- **结论（2026-08-24）：挂起**。实测证据显示收益有限：串行化方案只省
  1.8 GB 且 wall 翻倍；`count_keys_chunks` 接入后峰值不变。建议挂起；
  若未来大内存场景（真实宏基因组）吃紧再评估。
- **引用**：`notes/benchmarks/multik-complexity.md` 2026-08-23 晚节
  （"尝试后撤销"）。

### 1.6 `KmerTable .pkt` 持久化与 norm 桶表对齐（P3，可选）

- **现状**：`fq norm` 用自编码的桶表持久化（`keys`+`counts`），未用 pgr
  `count::save/load`（`.pkt`：PKTT magic + bincode 头）。
- **方向**：统一为 pgr `.pkt` 格式，或 pgr 扩展 `.pkt` 支持 norm 的桶表
  语义；低优先，仅在 norm 需要跨进程/跨版本缓存时做。
- **结论（2026-08-24）：挂起（可选）**。norm 目前无跨进程缓存需求，等有
  需求再做。
- **引用**：`notes/references/pgr.md` §3.6.3/§3.6.5。

## 2. 已完成（pgr 侧已落地，anchr 已接入，供追溯）

- **supermer 两段计数**（pgr `769f82f`，2026-08-14）：FastK 式
  minimizer/super-mer 两段计数，输出与 direct 逐字节一致；anchr 以
  `asm unitig --supermer` 接入，Cargo.toml rev 同步。
- **§12.3 计数优化清单全部落地**（pgr `b31af11`，2026-08-14）：
  自适应 minimizer（`min(12, max(5, ceil(k/4)), k-1)`）、stage-1 连续打包、
  借用切片 API（`build_table_slices*`）、stage-2 group/expand 并行——k=31
  lib 0.87 → 0.595 s；anchr 把 supermer 设为 **FASTA 默认计数**。
- **minimizer 单点事实来源**：pgr `supermer::minimizer_len`；anchr 两处内联
  公式（含缺 `k-1` 上界、截断除法）已统一改调 pgr（audit-asm.md 第 13 轮）。
- **MAX_K 256**（pgr `20069ca`）+ k-mer 校验（pgr `508a9f3`）；anchr 侧
  `-k` 上界同步 128→256。
- **kmer 七子命令 + GenomeScope**：`pgr kmer table/hist/gc/qhist/qcheck/gsize`
  （`--model` 为 GenomeScope 2.0 原生迁移），替代 fastk/GeneScope；模板
  `2_fastk` 已用。
- **runlist 替代 spanr**、**PAF cg:Z 兜底**、**`.loc` 索引**（FASTA/FASTQ +
  `#n` 消歧）、**BGZF reader/writer + `.gzi` 构建 API**、**依赖瘦身/审计**
  （bio/tera/regex/probminhash 等）。
- **`.gzi` 索引自动生成**（pgr `aa63388`，2026-08-23）：`open_indexed`/
  `open_fq_indexed` 内置 `ensure_gzi`（缺失/stale/`force_update` 判定与
  `.loc` 同规则），封掉基础层缺口；anchr `fq range` 移除手动
  `build_gzi_index` workaround（原为 2026-08-15 anchr 侧绕行），Cargo.toml
  rev 升至 `aa63388`。引用：`project-understanding.md` §8 风险 4。
- **supermer 质量门控**（pgr `359629f` + `d408920`，2026-08-23）：详见
  §1.2——FASTQ 现统一走质量门控 supermer，anchr 去掉 direct 回退。
- **批量排序 radix 复用**（anchr 侧改动，2026-08-24）：probe_stats /
  split_by_bridge 的 quicksort 换 pgr `radix_sort_bytes_par`（打包键字节 +
  payload），MG1655 wall -4.5%；§1.3 由此关闭，pgr 无新增 API。
- **`count_keys_slices`/`count_keys_chunks`**（pgr `8071a46`+`6a02584`，
  2026-08-23/24）：借用切片版未采用（内部仍 `Vec::extend` 合并）；所有权版
  `count_keys_chunks` 已接入 `build_direct_slices`（合并循环移交 pgr）。
  两者内存均与手动合并相同（峰值 2n 不变）；真正免合并的迭代器式计数仍
  是 §1.4 的核心待办。
- **fq/asm 迁移**（阶段 1-4，2026-08-15 销账）：pgr 移除 fq/asm/sam 命令，
  anchr 承接业务层；`sam to-rg`/`ihist` 已在 anchr（`src/cmd/sam/`、
  `libs/fmt/sam.rs`），模板 `2_insert_size` 已改用 `anchr asm` 链。

## 3. 明确不做（用户裁定，勿重提）

- **gzip 并行解压 / zlib-ng / libdeflate**（pgr 2026-08-09 裁定）：程序常被
  shell 并行包裹执行，pgr 侧保持单线程；inflate 内部已是 zlib-rs AVX2。
  → anchr todo 的"pgr 并行读 gz（暂缓）"同源，除非真实宏基因组/长读场景
  重新评估。
- **supermer 自动判断**（用户裁定）：pgr 不做 direct/supermer 自动切换；
  anchr 侧 FASTA/FASTQ 默认 supermer（FASTQ 走质量门控路径）即为此裁定
  的落地形态。
- **碎链 cg 位打包、pgi 长链链化、filterbytile/光学去重**：pgr 已裁定不做，
  与 anchr 无关（略）。

## 4. 过程性事项（pgr 仓库协作）

- **rev 更新流程**：pgr 基础 API 变更 → anchr 显式 bump Cargo.toml rev →
  重跑 `scripts/verify-migrate.sh`（双轨 golden，已历史化：pgr 现二进制已
  移除 fq/asm 命令，仅对迁移前 pgr 二进制有效）→ `scripts/asm-gate.sh
  smoke/single` 门禁。
- **本地 patch 发布差异**：`.cargo/config.toml` 的 `../pgr` patch 会掩盖
  "发布版 rev 与本地版"差异；发布/CI 前确认 patch 未生效（该文件 gitignore）。
- **文档同步**：pgr 功能落地后更新 `notes/references/pgr.md`（API → anchr
  使用点映射）与 `scripts/asm_gate.md` 基线（若输出字节变化，`smoke --write`
  复捕 golden）。

## 5. 重新评估门槛

- **supermer 质量门控落地** → ✅ 已执行（2026-08-23）：重跑 §12 基准表，
  FASTQ 去 direct 回退，`--supermer` 转正（见 `asm-unitig.md` §12.4）。
- **pgr 按数据自适应 minimizer（FastK 式 PAD_LEN 训练）** → 重评估短读折叠
  收益（当前 `min(12,max(5,ceil(k/4)))` 为启发式，非数据自适应）。
- **真实宏基因组/长读数据到位** → 重审 `fq merge` 嵌合、multik
  tip/weak_link、并行读 gz 等暂缓项（`notes/todo.md` §待验证）。
- **1.1 落地** → 用 `notes/benchmarks/multik-complexity.md` 的
  Lambda criterion + G37/MG1655 基准复测，输出必须逐字节一致（L1 golden）。

## 6. 相关文档索引

- pgr 侧盘点（pgr 视角对 anchr）：`~/Scripts/pgr/notes/references/anchr.md`
- pgr 基础设施分析（anchr 视角）：`notes/references/pgr.md`
- pgr 计数性能历史：`notes/design/asm-unitig.md` §12、`notes/benchmarks/multik-complexity.md`
- pgr 依赖策略与风险：`notes/project-understanding.md` §2.3/§7/§8
- pgr 外部命令使用：`templates/`（1_repetitive / 2_fastk / 2_merge / 2_quorum）
