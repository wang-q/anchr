# minimap2 (2.30-r1290)：minimizer 索引 + 线性 chaining + ksw2 比对（源码分析）

> 整理于 2026-08-24，纯源码分析。参考项目 lh3/minimap2，源码取自已解压的
> `/tmp/refs/metamdbg/metaMDBG-metaMDBG-1.4/ext/minimap2/`（metaMDBG 1.4 内嵌
> 快照，`MM_VERSION` "2.30-r1290-dirty"，2025-06 后；完整 11.3k 行 C）。
> 关联：[minibwa.md](minibwa.md)（同作者继任者，chaining/ksw2 同源）、
> [miniasm.md](miniasm.md)（minimap 的组装姊妹）、[asm-multik.md](../design/asm-multik.md)
> （"完美探针 vs minimap2 容错映射"对比）、QUAST 内部对齐器（见
> [quast.md](quast.md)）。

## 1. 概况

minimap2 是通用序列比对器：长读（PacBio/ONT/HiFi）、短读（`sr`）、RNA-seq
（splice）、asm-to-asm（`asm5`）、read 自比对（`ava-*`）都有 preset。核心是
**minimizer 采样索引 + 线性 chaining + ksw2 碱基比对**——不建 BWT/FM-index，
用 `k+w-1` 窗口内最小 k-mer 哈希做种子（固定长，非 SMEM 变长）。

**与 minibwa 的关系**（同一作者，算法同源）：

| 组件 | minimap2 | minibwa |
| :--- | :--- | :--- |
| 索引 | minimizer 桶哈希（`mm_idx_t`） | FM-index（bwa-mem） |
| 种子 | 固定 k-mer minimizer（w 窗口抽样） | 变长 SMEM（两轮） |
| Chaining | `mg_lchain_dp`（q_span 存 8 bit） | `mb_lchain_dp`（anchor.len 变长） |
| 比对 | `mm_align1`（ksw2 分区 DP） | `mb_align1`（同骨架，胶水不同） |
| mapQ | `mm_set_mapq2`（lr 公式） | 同上 + bwa-mem 式 sr 公式插值 |

## 2. 核心流程（map.c `mm_map_frag_core`）

```
query（1 或 2 段）→ collect_minimizers（mm_sketch：w 窗口最小 k-mer 哈希）
  → collect_seed_hits：查 mm_idx_t 桶 → seed hits（mm128_t 数组）
      ├─ mid_occ 阈值过滤（q_occ_frac / mid_occ）；低复杂度 sdust 掩蔽
      └─ occ>mid_occ 时后续按 max_occ 二级重链（短读 re-chain）
  → mg_lchain_dp（或 RMQ 变体）：线性 chaining → u[]（score<<32|cnt）
  → mm_gen_regs：chain → reg（region）→ mm_hit_sort（alt 处理）
  → chain_post：链后处理（合并/过滤）
  → mm_est_err：估计错误率 → mm_filter_strand_retained（链向过滤）
  → align_regs：逐 reg 走 mm_align1（ksw2 分区 DP + Z-drop）
  → mm_set_mapq2 → 输出（PAF/SAM）
```

长读且有 `bw_long` 时二次 re-chain（`mg_lchain_rmq`）；短读在重复区
（`rep_len>0`）且最佳链未覆盖全部片段时用 `max_occ` 重取种子再链一次。

| 核心块 | 机制 | 详见 |
| :--- | :--- | :--- |
| 索引 | minimizer 桶哈希：`1<<b` 桶、桶内 mm128_t 排序 | §3 |
| Seeding | mm_sketch（w 窗口最小 k-mer）+ 两级 occ 过滤 | §4 |
| Chaining | 线性 DP + 回溯（与 minibwa 同源） | §5 |
| 比对 | mm_align1：左/右延伸 + gap 填充 + Z-drop 分裂 | §6 |
| mapQ | mm_set_mapq2（identity × pen × (1-x²) × log） | §7 |

## 3. 索引（index.c）

`mm_idx_t`：`B` = `1<<b` 个桶（`mm_idx_bucket_t`），minimizer 哈希低 b 位选桶，
桶内 `mm128_t` 数组（`x` 高 1 bit 反链 + 32 bit tid + tpos；`y` 高 8 bit
kmer_span + 32 bit qpos）。构建：

1. 对参考每条序列 `mm_sketch` 收集 minimizer → `mm_idx_add` 按桶分入。
2. `worker_post` 逐桶排序（按位置），`mm_idx_post` 汇总桶内区间。

`mm_idx_get` 按 minimizer 哈希返回桶内连续区间（候选位置）。`mm_idx_cal_max_occ`
按参考长度估算平均/最大 occ（用于 seeding 过滤）。

## 4. Seeding（map.c / sketch.c）

`mm_sketch`（sketch.c）是经典 minimizer：

- 滚动维护正/反链 2-bit k-mer（`k≤28`，56 bit），`kmer[0]<kmer[1]` 决定链向，
  对称 k-mer（正反相同）跳过。
- 环形缓冲 `buf[256]` 存最近 `w` 个位置的最小值；窗口内新 min 出现时写出旧
  min，旧 min 滑出窗口时重扫窗口找新 min——**identical minimizer 全部写出**
  （同一窗口内相同哈希出现多次都作为种子，保证查全）。
- 可选 HPC（homopolymer-compressed，`is_hpc`）：同聚物压缩后取样，`kmer_span`
  存原始跨度（≤255）。
- `kmer_span` 写入 `y` 高 8 bit——**chaining 计分的 q_span 固定 8 bit**（这是
  与 minibwa 变长 SMEM 的关键差异）。

`collect_seed_hits`：查桶得候选 → 按 `max_occ`/`mid_occ` 两级过滤；`skip_seed`
跳过自身/低复杂度/过高 occ 的种子（`is_self` 用于自比对去重）。`mm_dust_minier`
用 sdust 掩蔽低复杂度 minimizer（`sdust_thres`）。

## 5. Chaining（lchain.c `mg_lchain_dp`）

与 minibwa 的 `mb_lchain_dp` **同源同构**（同一作者文件）：`f[i]=max(f[j]+sc)` +
`p[]` 回溯 + `v[]` 峰值 + `mg_chain_bk_end`（max_drop 截断）+ `compact_a`。
差异点：

- 计分（`comput_sc`）：`dq≤max_dist_x`、同段内 `dr`/`bw` 约束；
  `sc = min(q_span, dg)`；gap 惩罚 **`chn_pen_gap*dd + chn_pen_skip*dg +
  0.5*log2(dd+1)`**——多了 `chn_pen_skip`（跳变惩罚）；minibwa 无 skip 项。
- `q_span = aj->y>>32&0xff`（固定 minimizer 跨度）；minibwa 用 `ai->len`。
- `min_cnt` 约束链至少包含的锚点数；splice/多段（paired）时 `sidi!=sidj`
  允许跨段跳跃并给重叠端小加分。
- 2.30 新增 RMQ 变体 `mg_lchain_rmq`（krmq.h，块状 RMQ 优化大链）。

## 6. 碱基比对（align.c `mm_align1`）

与 minibwa `mb_align1` 同骨架：取链段（`mm_max_stretch`）→ 计算 DP 区间 →
左延伸（`KSW_EZ_EXTZ_ONLY|RIGHT|REV_CIGAR`）→ 首锚精确匹配 → 锚间 gap 填充
（先 `KSW_EZ_APPROX_MAX` 试探 Z-drop，`mm_test_zdrop` 判 1/2 后精确重跑）→
Z-drop 截断时 `mm_split` 分裂 reg → 右延伸 → `mm_align1_inv` 反链区补 INV。

ksw2 四套例程：`ksw_extz2_sse`（默认仿射）、`ksw_extd2_sse`（双仿射长 gap）、
`ksw_exts2_sse`（splice 分段）、`ksw_ll_sse`（线性空间，PE 预筛）。
`mm_align_pair` 按 `opt->a` 匹配分与 `opt->zdrop` 参数调用。

## 7. mapQ（hit.c `mm_set_mapq2`）

```
uniq_ratio = Σ(primary score) / (Σscore + rep_len)   // 重复区比例惩罚
pen_s1 = (score>100? 1 : 0.01*score) * uniq_ratio
pen_cm = min(pen_s1, cnt>10? 1 : 0.1*cnt)
mapq = identity * pen_cm * 40 * (1 - x²) * log(dp_max / match_sc)
       x = dp_max2 * subsc / dp_max / score0
       （短读 splice 特例：x = dp_max2/dp_max，忽略链分）
       （长读额外取 BWA-MEM 式 6.02*identity²*(dp_max-dp_max2)/a 的 min）
mapq -= 4.343 * log(n_sub + 1)；封顶 60；INV 恒 0
```

minibwa 的 lr 公式即此式；minibwa 另加 sr 公式与长度插值（见
[minibwa.md](minibwa.md) §3.5）。

## 8. 对 anchr 的启示

- **minimizer 索引是"定长 k-mer 容错映射"的轻量选择**：不需要 FM-index，
  索引即"哈希桶 + 排序位置"，Rust 移植成本远低于 BWT；与 `asm-map.md` §7.2
  的容错路线图一致（现有 `MapIndex` 排序索引已近似，补 chaining 即可）。
- **线性 chaining + 分区 DP 是"reads→参考/unitig"的标准容错管线**：asm-multik
  的"完美探针 vs minimap2 容错映射"对比中，multik 走完美匹配；若未来要
  容错 reads 回贴（纠错、评估），chaining/ksw2 是现成范本。
- **QUAST 内部用 minimap2 做 contig→参考对齐**（`quast_libs/ca_utils`），
  理解其参数（`asm5` 类默认、IDY/长度过滤）对解读错装报告有帮助。
- **minimizer 的 identical 全写、HPC、sdust 掩蔽**是种子质量控制的三个实用
  细节，值得在容错版种子设计时对照。
