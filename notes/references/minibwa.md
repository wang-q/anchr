# minibwa (0.7-r424)：bwa-mem × minimap2 混合短读比对器（源码分析）

> 整理于 2026-08-24，纯源码分析。参考项目为 lh3/minibwa，压缩包
> `/home/wangq/Downloads/minibwa-master.zip`（解压于 `/tmp/minibwa-master/`），
> `MB_VERSION` "0.7-r424-dirty"，即 NEWS.md 中 0.7-r421（2026-08-06）之后的开发快照。
> 配套论文在仓库 `tex/minibwa.tex`：Li H & Homer N, "Fast genomic read alignment
> with minibwa", arXiv 2606.15357。与 [miniasm.md](miniasm.md) 同属 lh3 系工具；
> 关联 [asm-multik.md](../design/asm-multik.md)（reads 容错映射/unitig 评估环节）。

## 1. 概况

minibwa 是 bwa-mem 的继任者：**bwa-mem 的变长 seed（SMEM）+ minimap2 的 chaining 与
ksw2 碱基比对**。短读速度约为 bwa-mem 的 3-4 倍、bwa-mem2 的 2 倍以上（同精度）；
也适用于准确长读（高噪声长读仍应使用 minimap2）。不支持下述场景：spliced
alignment、alternate contigs、非 directional 的 BS-seq。

**结构**：C 单目录工程，Makefile 产出单个 `minibwa` 二进制 + 可选 `libminibwa.a`
（API，见 `api-test/ex-one.c` / `ex-batch.c`）。依赖仅 zlib + 内嵌 mimalloc（可关，
`make mimalloc=0` 回退系统 malloc+kalloc）+ libsais（SA 构建，可选 OpenMP）；x86
需 SSE4.2、ARM 需 NEON。默认构建包含 GPL 的 `bwtgen.c`/`QSufSort.c`（低内存 BWT
构建），`make gpl=0` 可生成非 GPL 二进制（Apache2 分支无 GPL 代码）。

`dev.md` 给出的组件来源对照表：

| 组件 | 来源 | 修改 |
| :--- | :--- | :--- |
| FM-index | bwa-mem | 近相同；SA 采样率 1/32→1/16；API 改半开区间 |
| SMEM | ropebwt3 | 重写（Gagie 算法）并批量化 |
| SA 查询 | ropebwt3 | 批量方式不同 |
| Seeding | bwa-mem | 不同算法（两轮 SMEM） |
| Chaining | minimap2 | 适配变长 seed |
| Alignment | minimap2 | 同 ksw2 例程、不同胶水代码 |
| Pairing | bwa-mem | 带比对前过滤（7-mer 预筛） |

### 1.1 核心算法与流程总览（先读这节）

**一句话**：对每条 read 做两轮 SMEM（标准 SMEM + 亚 SMEM）得到变长 seed，转成
anchor（目标坐标 + 长度）后走 minimap2 式线性 chaining，chain 经主/次掩蔽成为 hit，
再沿 anchor 骨架用 ksw2 分区做碱基比对（左/右延伸 + gap 填充 + Z-drop 分裂），
最后按短读（bwa-mem 式）/长读（minimap2 式）公式算 mapQ；PE 模式下补 insert
分布估计、proper-pair 与 mate rescue。短读/长读参数按 read 长度指数插值自适应。

```
reads（fa/fq，gzip 透明；mini-batch 读入）
  ├─ mb_opt_adap：按 qlen 在 sr 与 lr 参数间指数插值（min_len=100, mid_len=2000）
  ├─ 4-bit 编码（meth 模式另做 C2T/G2A 转换）
  ├─ mb_seed_intv(_batch)：pass1 标准 SMEM（min_len=19, occ≥1）
  │                        pass2 亚 SMEM（区间 ≥2×min_len 且 occ≤max_sub_occ=10 时）
  ├─ mb_anchor：SMEM 区间 → anchor（tid/rev/tpos/qpos/len）
  │    ├─ 10-mer SA 区间缓存 + 批量 SA 查询（20 个一批，prefetch）
  │    ├─ occ>max_occ=250 时在区间内均匀抽样
  │    ├─ meth：mb_anchor_split_meth 按甲基化兼容性再切分
  │    └─ 排序 + mb_anchor_dedup（两轮 seeding 产生的包含 anchor 滤除）
  ├─ mb_lchain_dp：线性 chaining（f/p/v DP + 回溯，变长 seed 计分）
  │    └─ 长读且存在大 gap 时：bw_long 二次 re-chaining
  ├─ mb_gen_hit：chain → hit（hash^score 排序打散平局）
  ├─ mb_set_parent：查询端覆盖掩蔽 → 主/次关系；mb_select_sub 按 pri_ratio 保留
  ├─ mb_align_skeleton：逐 hit 沿 anchor 骨架分区 DP
  │    ├─ 短读：mb_max_stretch 取主链段；长读：mm_fix_bad_ends + 坏 seed 过滤
  │    ├─ 左/右延伸（KSW_EZ_EXTZ_ONLY）+ anchor 间 gap 填充（ksw_extz2/d2_sse）
  │    ├─ Z-drop 截断 → mb_split_hit 分裂 hit；反链区 mb_align1_inv 补 INV
  │    └─ mb_filter_hits（dp_max/min_chain_score 门）+ mb_hit_sort
  ├─ mb_set_parent / mb_select_sub / mb_set_sam_pri（对齐后二次）
  ├─ mb_set_mapq（sr=bwa-mem 式，lr=minimap2 式，中间长度插值；高覆盖/seed_ratio 惩罚）
  └─ PE：mb_pestat（insert 估计）→ mb_pair_hits（proper pair）
       → mb_ungap（7-mer + Hough 式投票预筛）→ mb_matesw（rescue）→ PE mapQ
```

| 核心块 | 机制 | 详见 |
| :--- | :--- | :--- |
| FM-index | 128nt/块 + 每 64nt 预存计数；10-mer SA 区间缓存 | §3.2 |
| SMEM | Gagie 算法；批量状态机 + prefetch 隐藏延迟（~2.5×） | §3.2 |
| Seeding | 两轮 SMEM（标准 + 亚 SMEM） | §3.3 |
| Chaining | minimap2 线性 DP，变长 seed 计分 + 回溯 | §3.4 |
| 碱基比对 | ksw2 SSE 分区 DP；Z-drop 分裂；INV 检测 | §3.6 |
| PE | insert 估计 + proper pair + 7-mer 预筛 rescue + PE mapQ | §3.7 |
| 并行 | kt_pipeline 3 步流水 + kt_for；每线程 kalloc arena | §3.8 |

## 2. 数据结构

| 类型 | 文件 | 说明 |
| :--- | :--- | :--- |
| `mb_bwt_t` | `bwt.h` | FM-index：`primary`、`L2[5]` 累计计数、`data`（64B/块：4×u64 计数 + 128nt 2-bit BWT）、`pre` 10-mer 区间缓存、`sa` 采样 SA（率 1/16） |
| `mb_sai_t` | `bwt.h` | SA 区间：`x[0]/x[1]` 前后端点、`size`、`info`（低 32 位=区间终点，高 32 位=起点）——半开区间，与 ropebwt3 一致 |
| `mb_smem_entry_t` | `bwt.h` | 批量 SMEM 条目：输入 `min_len/min_occ/st/en/q/v` + 状态机 `stage/x/i/kmer/p` |
| `mb_anchor_t` | `mbpriv.h` | seed 落点：`sid=tid<<1|rev`、`len`、`qpos`（最后一位的 query 坐标）、`tpos`、`flag/flt` |
| `mb_hit_t` | `minibwa.h` | 比对结果：`tid/ts/te/qs/qe`、`score/score0`、`parent/n_sub/subsc`、`mapq`、`p:mb_extra_t*`；位域 `rev/proper_pair/sam_pri/flt/inv/split/frac_high/seed_ratio` |
| `mb_extra_t` | `minibwa.h` | `cigar[]` + `dp_score/dp_max/dp_max2`（mapQ 用）+ `n_ambi` |
| `l2b_t` | `l2bit.h` | 2-bit 参考存储：contig 目录（支持 >2^32 的 contig）、`pac` 2-bit 序列、`ambi/mask` 区间表 |
| `mb_pestat_t` | `mbpriv.h` | PE insert 统计：`lo/hi` proper 边界、`avg/std`、`failed` |
| `mb_opt_t` | `minibwa.h` | 全部参数：seeding/chaining/hit/alignment/pairing/I/O 五组 |

**坐标约定**：anchor 的 `tpos` 是"最后一位的坐标"；链内使用拼接坐标
`ctg->off*2 + ctg->len*rev + cst`（正链在前、反链在后），排序后减回。`sid` 用
`tid<<1|rev`，与 miniasm 的双向图顶点编码同思路。

## 3. 阶段源码分析

### 3.1 索引构建（index.c / l2bit.c / bwtgen.c）

`minibwa index` 产出 `.l2b`（2-bit 参考）+ `.mbw`（BWT+SSA）；`--meth` 时额外产出
`.meth.mbw`（3 碱基基因组的 BWT）。流程：

1. `l2b_import`：kseq 读 FASTA → `l2b_format_seq`（歧义碱基按随机种子替换成
   ACGT、软掩码区记录进 `mask` 区间）+ `l2b_add_seq`（2-bit 编码进 `pac`）。
2. `mb_bwt_libsais`：把全基因组拼成"正链+反链"两条（meth 时拼 4 条：c2t_f、
   g2a_f、g2a_r、c2t_r）→ libsais / libsais64 / 对应 OpenMP 变体算 SA（长度
   ≤INT32_MAX 时用 32 位 SA，内存减半）→ `sa_to_bwt` 转 BWT + 采样 SSA（丢弃
   sentinel，返回 primary）。
3. `mb_bwt_init_from_raw`：字节 BWT → 紧凑 128nt/块布局（见 §3.2），计算 `L2`。
4. 低内存模式（`-l`，默认编译含 GPL）：`l2b_save_pac` → `bwtgen.c`（BWT-SW
   分块算法，block_size 默认 10m）→ `raw2bwt` 重编码 → `gensa` 补采样 SA。

`fa2bit`/`genbwt`/`genraw`/`raw2bwt`/`gensa` 是把上面拆开的独立调试子命令。

### 3.2 FM-index 与 SMEM（bwt.c）

**BWT 布局**（`mb_bwt_init_from_raw`）：每 128nt 一个 64B 块 = `u64[4]` 计数 +
`u64[4]`（=u32[8]）2-bit 序列。每个计数 u64 低 56 位存累计 A/C/G/T 数，高 8 位存
下一个 64nt 内的计数（`BWT_CNT_SHIFT=56`）。`data_len = ((len+127)/128*4 +
((len+127)/128+1)*4)` 个 u64。rank 用 `bwt_block`/`bwt_B0` 宏取块。

`mb_bwt_cache(bwt, 10)`：预计算全部 10-mer 的 SA 区间（4^10=1M 项 `mb_sai_t`，
每项 32B，共 32MB），`mb_bwt_back` 在 `pos-st >= pre_len` 时直接查表跳步而非逐碱基
扩展——这是 SMEM 提速的关键之一（减少随机内存访问）。

`mb_bwt_smem`（Gagie 算法，ropebwt3 同款）：
1. 在 `[x, x+min_len)` 内找最后一个 N；有 N 则跳到其后。
2. `mb_bwt_back` 从 `x+min_len-1` 向后扩展建立初始区间（min_occ 过滤）。
3. 向前扩展至不能扩展或遇 N，得 SMEM 区间（`p->size`、`info=(x<<32)|j`）。

`mb_bwt_smem_batch`：tiny_queue 驱动的多序列状态机（stage 1→2/5→3→4），各序列
轮流前进一步，`mb_bwt_block_prefetch` 提前取下一块，隐藏随机访问延迟（dev.md：
SMEM 查找提速 ~2.5×）。`mb_bwt_sa_batch` 同理批量解 SA。

### 3.3 Seeding 与 anchor 生成（seed.c）

`mb_seed_intv` 两轮：
- pass1：标准 SMEM（`min_len=19, min_occ=1`），得到全部 SMEM 区间。
- pass2：对"长度 ≥2×min_len 且 occ ≤ max_sub_occ(10)"的 SMEM，在其区间内再找
  `min_occ=size+1` 的亚 SMEM——低复杂度大区间被更高特异性 seed 替代。

`mb_seed_intv_batch`：与单条版逻辑相同，50 条一批走 `mb_bwt_smem_batch`。

`mb_anchor`：SMEM 区间 → anchor 落点。
- `mb_seed_sort_dedup`：按 `{x[0], size, info}` 排序去重。
- 相同 `{x[0], size}` 的区间合并为一份 SA 区间；`occ≤max_occ` 全取，否则均匀抽样
  （`step=(size-j)/(max_occ-n)`）。
- `process_batch` 每 20 个区间一批调 `mb_bwt_sa_batch`，再 `l2b_intv2cid` 把 SA
  坐标映射回 contig/strand（meth 模式用 `l2b_intv2cid_meth` 过滤不兼容链）。
- 排序（拼接坐标）后 `mb_anchor_dedup`：向后最多看 100 个，滤掉完全包含于更长的
  同链 anchor——minimap2 不会产生这种重复，是两轮 seeding 特有的。

### 3.4 Chaining（lchain.c）

`comput_sc`（变长 seed 计分）：
```
dq = ai.qpos - aj.qpos;  dr = ai.tpos - aj.tpos
要求 dq,dr > 0 且 ≤ max_dist + ai.len；dd = |dr-dq| ≤ bw（bandwidth）
dg = min(dr,dq)；sc = min(ai.len, dg)
若有 gap（dd>0）：sc -= chn_pen_gap*dd + 0.5*log2(dd+1)
```
其中 `chn_pen_gap = chain_gap_scale(0.8) * 0.01 * min_len`——与 minimap2 的
`min(span) - gap_pen` 一致，但 span 取 seed 长度而非固定 minimizer。

`mb_lchain_dp`：`f[i]=max(f[j]+sc)`，受 `max_iter`（回看窗口）与 `max_skip`
（跳过启发，`t[j]==i` 计数，超限 break）约束，并用 `max_ii` 补救可能漏掉的最优
前驱。`mb_chain_backtrack` 从 `f≥min_sc` 的 anchor 按分数降序回溯不相交链
（`t[]` 标记），`max_drop=bw` 截断掉分数骤降的尾部；得分不足的链丢弃。输出
`u[]`（`score<<32|n_anchors`），`compact_a` 把链内 anchor 压实并按 tpos 重排，
便于相邻链合并（长读 re-chaining 场景）。

### 3.5 Hit 处理与 mapQ（map-algo.c）

- `mb_gen_hit`：chain → hit；排序键 `u[i] ^ mb_hash64(tpos)+mb_hash64(qpos)^hash`
  （hash 由 qname+len+seed 派生），平局顺序随机化；`score0` 保留原始链分。
- `mb_set_parent`：按查询端覆盖掩蔽——新 hit 与既有 primary 的重叠满足
  `ol/min - uncov/max > mask_level(0.5)` 且未覆盖长 ≤ mask_len 时归为 sub；
  `update_sub` 同时比较 DP 分（`dp_max2`、`n_sub`），供 mapQ 惩罚。
- `mb_select_sub`：保留 `score ≥ pri_ratio(0.5)*primary` 或 `score+min_diff ≥
  primary` 的次级（最多 `best_n`）。
- `mb_set_mapq`：短读公式
  `6.02 * x² * (dp_max-dp_max2)/a`（`x=identity²*(blen<50?1:3/log(blen))`，注释
  说明 3.0 是 bwa-mem 的 bug 值、为兼容故意保留）；长读公式（minimap2）
  `pen_chn * identity * 40 * (1-x²) * log(dp_max/a)`（`x=dp_max2/dp_max` 乘
  subsc 校正）；中间长度按 `pow(2, 1-qlen/max_sr_len)` 插值。最后减
  `4.343*log(n_sub+1)`，乘 `frac_high`（高覆盖占比）与 `seed_ratio`（meth 切分
  后剩余 seed 比例）惩罚，封顶 60。
- `mb_sync_high_cov`：把所有 hit 的 `frac_high` 同步为最大值——高重复区 read
  本来就不该信，减少在这些区域的对齐/配对努力（dev.md 的"reduced effort"）。

### 3.6 碱基比对（align.c）

`mb_align_skeleton` 对每个 hit 调 `mb_align1`：
1. **选链段**：短读用 `mb_max_stretch`（取分数最高的连续段）；长读先
   `mm_fix_bad_ends`（修剪链端坏 anchor，允许 10bp 余量）再 `mm_filter_bad_seeds`
   （按 gap 长度/延伸距离过滤孤立 seed）。
2. **定 DP 区间**：以首尾 anchor 为中心，按 `max_gap` + 可承受的 gap 开销（
   `(l*a+end_bonus-q)/e`）外扩左/右边界——注释强调区间太大太小都会丢比对。
3. **左延伸**：反向序列后 `KSW_EZ_EXTZ_ONLY|RIGHT|REV_CIGAR` 跑 ksw2。
4. **首个 anchor 精确匹配**直接计分。
5. **gap 填充**：相邻 anchor 之间若跨度 ≥min_ksw_len 或带 `MB_SEED_LONG_JOIN`
   标记则跑 ksw2；先 `KSW_EZ_APPROX_MAX`（近似 Z-drop）试探，`mm_test_zdrop`
   判 1（普通）/2（反链），再按精确 Z-drop 重跑；长 anchor 时裁剪 `d1` 避免重复
   匹配。
6. **Z-drop 截断**：`ez->zdropped` 时把剩余 anchor 用 `mb_split_hit` 分裂成新的
   hit（`split|=1/2`），下一轮处理；`split_inv` 触发 `mb_align1_inv`——两个同链
   hit 之间的反链区用 `ksw_ll`（线性）找种子再扩展，补一条 INV hit（结构变异
   检测，mapQ=0）。
7. **右延伸**同左延伸；最后 `mb_update_extra` 补 `dp_score`、`n_ambi`、CIGAR
   与 MD/cs 标记。

ksw2 三套例程：`ksw_extz2_sse`（默认仿射）、`ksw_extd2_sse`（长 gap 双仿射，
`q2/e2`）、`ksw_ll_*`（线性空间，PE rescue 预筛用）。dev.md 提到 SIMD 例程相对
minimap2 有小幅加速，后续会回传 minimap2。长读模式在全部 hit 对齐后再
`mb_update_dp_max`：用"事件 identity"重估 `dp_max`（gap 按 `b2*log2(1+len)` 惩罚、
未覆盖端按 `(qlen-span)/b2` 折算），使 mapQ 更稳。

### 3.7 PE 配对（pe.c）

- `mb_pestat`：从首批 proper pair（`n_pe≥20` 或未用 `-I` 时）按 4 个方向统计
  insert 分布，得到 `lo/hi/avg/std`；默认 `pe_avg=400, pe_std=100, lo=50, hi=800`。
- `mb_pair_hits`：按链分排序两端 hit，找 proper pair（方向/距离落入分布），
  记录 `proper_pair` 与配对分 `score`。
- `mb_ungap`：**7-mer 哈希 + Hough 式投票**——query 的 7-mer 建表，target 每出现
  同一 k-mer 就向对角线 `i-h[x]` 投票（`a[i-h[x]]++`），最高票即无 gap 最优偏移；
  `max_ug≥10 && ≥len/2 && n_good==1` 时用它缩小 SW 区间。这是 mate rescue 前的
  廉价过滤，避免对每个候选都跑全 SW（dev.md 点名的启发式）。
- `mb_matesw`：对未配对端（proper_pair=0 且 `dp_max ≥ best - pen_unpair*a`，
  最多 `max_rescue=10` 个候选），在伙伴位置 ±insert 区间内取参考片段 →
  `mb_matesw_core` → `mb_ungap` 预筛 → `ksw_ll` 线性 SW → `ksw_extz2` 精比对；
  成功则把 rescued hit 插入对方 hit 列表。
- `mb_pair`：PE mapQ = `6.02*identity²*diff/a - 4.343*log(n_sub+1)`（`diff` 为
  配对分与次优分差），乘 `(1-.5*(frac_high1+frac_high2)/255)` 与 seed_ratio 惩罚；
  单 hit 端取 `max(mapq_se, mapq_pe)`，多 hit 端向 `mapq_pe` 收敛。

### 3.8 主流程与并行（map-main.c / kthread.c）

`mb_map_file` 用 `kt_pipeline(pl_thread, worker_pipeline, 3)` 三级流水：
- **step 0 读**：`mb_bseq_read`/`mb_bseq_read_frag` 按 `mb_size`（默认 100Mb）
  mini-batch 读入；按 qname 归组 frag（PE 成对），截掉 `/1` `/2` 后缀；按
  `sb_len=1Mb / sb_seq=24` 再切 sub-batch。
- **step 1 映射**：`kt_for` 并行跑 `worker_for_se_batch`：先整批 `mb_seed_intv_batch`
  （一次 SMEM 批量查找），再逐条 `mb_map_sai`；PE 时先估 insert 再 `worker_for_pe`
  并行配对。每线程独立 `mb_tbuf`（kalloc arena），超过 `cap_kalloc` 重置。
- **step 2 输出**：逐 frag 调 `mb_format` 写 SAM（primary + 次级，`out_n/out_s`
  门控，XA 标签编码 secondary）或 PAF；写完释放本 batch。

`mb_map`（单条 API）与 `mb_map_batch`（批量 API）复用同样算法路径；
`api-test/ex-one.c` 展示最小集成：`mb_idx_load` + `mb_opt_init` + `mb_map` +
遍历 `hit[]`（CIGAR 在 `h->p->cigar[]`，不含软/硬裁剪）。

## 4. 与 bwa-mem / minimap2 的关键差异（dev.md 对照）

1. **SMEM 实现不同**：Gagie 算法 + 10-mer SA 区间缓存 + 批量状态机 prefetch；
   且 seeding 用两轮 SMEM（bwa-mem 用单轮 + 树状回溯）。
2. **SA 批量查询**：`mb_bwt_sa_batch`（bwa-mem2 同款技巧）。
3. **Chaining**：弃用 bwa-mem 的树/扩展，改用 minimap2 线性 chaining；变长 seed
   计分（§3.4），bwa-mem 的扩展代码整体删除。
4. **长读 re-chaining**：`bw_long` 二次 chaining + 大带宽 gap 填充。
5. **mate rescue 前过滤**：7-mer + Hough 投票的 `mb_ungap`（§3.7）。
6. **高重复区降级**：`frac_high` 标记 + mapQ 惩罚，减少无意义对齐/配对。
7. **BS-seq 原生**：`index --meth` 建 4 条链（c2t/g2a × 正/反）的 FM-index，
   `map --meth` 按 read1/read2 分别走 C2T/G2A；只支持 directional 方案。
8. **索引格式**：`.l2b`（long-2bit，contig 长度可超 32 位）+ `.mbw`；SA 采样率
   1/16（bwa-mem 为 1/32）。
9. **CLI**：`mem` 子命令模仿 bwa-mem 命令行（兼容常用选项，不支持的被静默忽略，
   输出不保证逐字节一致）；另有 `-H` 头注入、`--mmap`、`-I` 指定 insert、
   `--outs` 跳过差 hit 等新选项。

## 5. 对 anchr 的启示

- **变长 seed + 线性 chaining 是"精确/近精确 reads → 参考"的标准组合**：与
  asm-multik 的"完美匹配探针"互补——reads 纠错、评估、辅助映射环节可参考此管线；
  高噪声长读场景仍应 minimap2。
- **批量 SMEM 状态机 + 10-mer 缓存 + SA 批量查询**是内存延迟隐藏的经典范式，
  Rust 移植时值得对照（`mb_bwt_smem_batch` 的 tiny_queue 状态机比逐条循环
  复杂但收益 ~2.5×）。
- **`mb_ungap` 的 k-mer + 对角线投票**是"便宜地排除劣候选"的轻量思路，适合做
  大规模候选过滤的前置闸门。
- **mapQ 混合公式**（短读 bwa-mem 式、长读 minimap2 式、长度插值、高覆盖/亚
  seed 惩罚）可直接作为评估读数；`dp_max2`/`n_sub`/`frac_high` 三要素缺一不可。
- **高重复区降级策略**呼应 AGENTS.md 错装判定纪律：重复区 reads 本就不可靠，
  减少努力不损失真实精度；但 ground truth 仍需 quast 等权威全比对。
