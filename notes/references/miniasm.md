# miniasm (0.3-r179)：噪声长读 OLC 组装器与 string graph 参考实现（源码分析）

> 整理于 2026-08-24，纯源码分析。仓库内 `miniasm-master/`（v0.3-r179，
> `MA_VERSION`，2018-07 后的快照）被自身 `.gitignore`（`*`）完全忽略，
> 仅作参考资料，不是本项目的一部分。配套论文即仓库内 `tex/miniasm.tex`：
> Li H, "Minimap and miniasm: fast mapping and de novo assembly for noisy
> long sequences", Bioinformatics 32(14):2103-10, 2016。
> 关联：string graph 调研（Myers 2005 实证实现，见 §5）、
> [asm-olc.md](../design/asm-olc.md)、[canu.md](canu.md) / [celera.md](celera.md)。

## 1. 概况

miniasm 是 minimap 的姊妹工具：输入 all-vs-all 长读自比对（PAF，通常由
`minimap2 -x ava-pb` / `ava-ont` 生成），输出 string graph 或 unitig 的 GFA。
它是"极简 OLC"的标杆——**不做纠错、不做 consensus**，unitig 序列就是把
read 片段直接拼起来，因此碱基错误率与原始 reads 同级；后续需 racon 等
consensus 工具抛光。代价是快：含 mapping 约 3 分钟组装一个细菌基因组，
C. elegans 40×（16 CPU）约 10 分钟，N50 1.94 Mb。

**结构**：C 单目录工程，两个可执行：

| 可执行 | 作用 |
| :--- | :--- |
| `miniasm` | 主程序（`main.c` + `hit.c`/`asg.c`/`asm.c`/`paf.c`/`sdict.c`/`common.c`/`sys.c`） |
| `minidot` | PAF → EPS dot plot（`dotter.c`，含 `mixed_numcompare` 自然排序） |

依赖仅 gcc + zlib + libm；数据结构来自 klib 头文件（`khash.h`/`kseq.h`/
`ksort.h`/`kvec.h`/`kdq.h`）。`Makefile` 链接 `-lpthread` 但代码未用线程——
miniasm 是单线程的，并行全在 minimap 侧。

### 1.1 核心算法与流程总览（先读这节）

**一句话**：按覆盖度做两遍 read 选择（粗→细），把剩余 reads 的 dovetail
overlap 建成 Watson-Crick 完备的双向 string graph，经传递归约（Myers 2005）、
剪 tip、pop 气泡、多轮短 overlap 移除后，沿无分歧路径双向延伸合并出 unitig，
最后从 reads 里切片段拼出 unitig 序列。

```
PAF（all-vs-all read 自比对，minimap -x ava-pb/ava-ont）
  ├─ Step 0（可选 -R）ma_hit_no_cont：双 pass 预删 clearly contained reads（不落内存）
  ├─ Step 1  ma_hit_read：读 PAF → sdict 序列字典 + ma_hit_t 数组（-b 时双向弧复制）
  ├─ Step 2  1-pass 粗选：ma_hit_sub（每个 read 找最长 ≥min_dp 覆盖区间）
  │          → ma_hit_cut（hit 坐标裁剪进 sub 区间）→ ma_hit_flt（粗过滤 + 估覆盖度 cov）
  ├─ Step 3  2-pass 精选：ma_hit_sub（更严，end_clip=min_span/2）→ ma_hit_cut
  │          → ma_hit_contained（删 contained + sd_squeeze 重编号）
  ├─ Step 4  图清洗（asg.c）：
  │          4.1 asg_arc_del_trans 传递归约（Myers 2005，gap_fuzz 容差）
  │          4.2 asg_cut_tip 剪短 tip → asg_pop_bubble 压气泡（bub_dist）
  │          4.3 n 轮 asg_arc_del_short（阈值 min→max drop ratio 递增），每轮后补 tip/bubble
  │          4.4 asg_cut_internal 短内部序列 → asg_cut_biloop 小双向环 → tip/bubble
  │          4.5 asg_arc_del_short（final_ovlp_drop_ratio 0.8 激进版）
  └─ Step 5  ma_ug_gen 双向延伸合并 unitig → ma_ug_seq 拼 read 序列 → GFA（S/L/a/x 行）
```

`-S INT`（stage）可逐段开关：1=读映射、2/3=1-pass、4/5=2-pass、6=传递归约、
7=tip/bubble、9=多轮短 overlap、10=internal/biloop、11=最终短 overlap——
是很好的分阶段调试/复现手段，对应论文 Methods 的每一步。

## 2. 数据结构

| 类型 | 文件 | 说明 |
| :--- | :--- | :--- |
| `ma_hit_t` | `miniasm.h` | 一条 read 映射：`qns` 高 32 位=query id、低 32 位=query start；`qe/ts/te` 端点；`ml:31,rev:1` 匹配数与方向；`bl:31,del:1` block 长度 |
| `ma_sub_t` | `miniasm.h` | 每个 read 保留的"好区间"：`s/e`（覆盖度选择后保留的起点/终点）、`del` |
| `asg_t` | `asg.h` | string graph：`seq[]`（顶点长度/删除位）+ 按起点分组的 `arc[]` + `idx[]` 弧索引；`is_srt`/`is_symm` 维护排序/对称不变量 |
| `asg_arc_t` | `asg.h` | 弧：`ul` 高 32 位=起点链、低 32 位=overlap 前剩余长度；`v` 终点链；`ol:31` 重叠长度；`del:1` 软删除 |
| `sdict_t` | `sdict.h` | read 名字→id 字典（khash `KHASH_MAP_INIT_STR`），`sd_squeeze` 删除后压缩重编号 |
| `ma_utg_t` | `miniasm.h` | unitig：`len/circ`、`start/end`（图端点链）、`a[]`（read id<<33|strand<<32|len 序列）、`s`（拼出的序列） |

**顶点编码**：双向图中每个 read 是两个顶点 `v = id<<1 | strand`，
补链 `v^1` 即反向互补端点。**弧几何**：弧 `u→v` 携带
`l = asg_arc_len = ul`（弧首的 read 上未参与重叠的 5' 端剩余长度）与
`ol`（重叠长度），满足 `read_len = l + ol`。所有删除都是 `del` 位软标记，
`asg_cleanup`（硬删除 + 基数排序 + 重建 `idx`）后才生效，避免遍历中改结构。

## 3. 阶段源码分析

### 3.1 PAF 读取（paf.c / sdict.c）

`paf_open` 用 zlib `gzopen` 透明支持 gzip 与 stdin（`-`）；`paf_parse` 只解析
前 12 列（name/len/start/end/strand/tname/tlen/tstart/tend/ml/bl/mapq），
列不足则整行跳过。`ma_hit_read` 逐行过滤
`qe-qs < min_span || te-ts < min_span || ml < min_match`，把名字登记进
`sdict_t`（khash，名字→id，O(1) 去重）；`bi_dir`（默认开）时对
q≠t 的每条映射再复制一条反向记录，保证图对称输入的完备性。

### 3.2 两遍 read 选择（hit.c）

#### ma_hit_sub：最长高覆盖区间（两遍都靠它）

对每个 query read，收集其它 read 映射到它身上的区间 `[qs,qe)`（跳过自匹配
`tn==qid` 与 `ml < bl*min_iden` 的低质量映射），所有 start/end 事件排序后
**扫描线**求覆盖深度 dp：记录 dp 从 `<min_dp` 升到 `≥min_dp` 的区间起止，
取**最长**一段（代码顺带维护次长段但未消费）。第二遍调用时
`end_clip = min_span/2`，先把每个映射两端各剪掉 `end_clip`（要求"距其它
read 端部 ≥min_span/2 的覆盖"才算数），因此第二遍更严。结果写回
`sub[qid].s/.e`，`del=1` 表示该 read 无好区间（低覆盖/污染 reads 在此淘汰）。

#### ma_hit_cut：hit 坐标裁剪

把每条 hit 的两端坐标同时裁剪到 query/target 各自 `sub` 区间之内
（`ma_hit2arc` 的几何之前先做），再平移成 sub 内坐标；裁剪后
`qe-qs < min_span || te-ts < min_span` 的映射丢弃。实现上分 rev/非 rev
两套分支，容易出 off-by-one 类 bug——anchr 移植时若需要可写性质测试覆盖。

#### ma_hit_flt：粗过滤 + 覆盖度估计

用 `ma_hit2arc`（§3.3）把每条映射分类：保留 dovetail overlap 与 contained
（`MA_HT_QCONT/TCONT`），丢弃内部匹配（`MA_HT_INT`）。同时累计
`tot_dp/tot_len` 估出粗略覆盖度 `cov`（用于日志，实际流程不消费该值）。
此步是 1-pass 的收尾，阈值放宽到 `max_hang*1.5`、`min_ovlp*0.5`。

#### ma_hit_contained / ma_hit_no_cont：contained read 移除

2-pass 末尾（或 `-R` 双 pass）删除被其它 read 完全包含的 reads：
- 内存版 `ma_hit_contained`：对每条 hit 用 `ma_hit2arc` 分类，`QCONT` 删
  query、`TCONT` 删 target；`sd_squeeze` 把存活的 reads 前移重编号并返回
  旧 id→新 id 映射，同时重写 `hit[]` 里的 id。
- `-R` 版 `ma_hit_no_cont`：**第一遍不存 hit**，只流式统计"谁被谁包含"
  （`r.ql>>1 > r.tl` 即 query 明显更长时看 target 是否挂在 query 中段，
  用 `max_hang>>2` / `max_hang<<1` 的宽松/严格双阈值判断两端悬垂），
  把 contained read 名字塞进 excl 字典；第二遍 `ma_hit_read` 直接跳过它们。
  这样峰值内存大幅下降，但 PAF 必须是普通文件（不能是流）。

### 3.3 建图：ma_hit2arc 映射分类（miniasm.h 内联）

`ma_hit2arc(h, ql, tl, max_hang, int_frac, min_ovlp)` 是**几何核心**，论文
Algorithm 1（ClassifyMapping）的代码版：

```
tl5/tl3 = target 在 query 链方向上的 5'/3' 端悬垂长度（rev 时对调）
ext5 = min(qs, tl5), ext3 = min(ql-qe, tl3)   // 应重叠却未重叠的部分
若 ext5/ext3 > max_hang，或 (qe-qs) < (qe-qs+ext5+ext3)*int_frac → MA_HT_INT
若 qs<=tl5 && ql-qe<=tl3                      → MA_HT_QCONT（query 被包含）
若 qs>=tl5 && ql-qe>=tl3                      → MA_HT_TCONT（target 被包含）
否则 dovetail：u = 起点链、v = 终点链、l = 重叠前剩余长度
   l<min_ovlp（任一端重叠段 <min_ovlp）        → MA_HT_SHORT_OVLP
```

注意与论文的差异：代码版多了 `int_frac`（内段/（内段+悬垂）≥0.8）比例判定，
论文版是 `overhang > min(o, maplen*r)`——思路一致但代码版更严（每侧悬垂
单独限长 + 内段比例），都兜底"悬垂占比过大"的内部匹配。`ma_sg_gen` 逐 hit
调它，只收 dovetail 弧；**自匹配**特判：反向全长自匹配（PacBio 特有伪影）
把该 read 整体 `del`。

### 3.4 图清洗（asg.c）

#### 传递归约（Myers 2005，asg_arc_del_trans）

对每个顶点 v，取全部出弧中最大剩余长度 `L = max_w len(v→w)` 再加
`gap_fuzz` 作预算：若存在邻居 w 及 `w→x`（x 也是 v 的直接邻居）满足
`len(v→w) + len(w→x) ≤ L + fuzz`——即经 w 的路径不比 v 最长的直接弧更长——
则 `v→x` 判为传递弧删除。实现用 `mark[]` 三态（1=直接邻居、2=可经一跳
到达），内层循环利用弧已按剩余长度排序、`asg_arc_len` 单调递增做提前退出。
删除后 `asg_symm` 保持对称性。期望 O(|E|)，与 Myers 论文一致；`gap_fuzz`
（默认 1000）容忍 read 端部误差。

`asg_symm` 本身是两个步骤：`asg_arc_del_multi` 去掉同一起点到同一终点的
重复弧（每条映射只保留最长 overlap），`asg_arc_del_asymm` 删除"有来无回"
的非对称弧（u→v 存在但 v'→u' 缺失），之后置 `is_symm=1`——气泡检测
`asg_pop_bubble` 前置依赖这个不变量。注意该对称化在**每次**结构性删除
（传递归约/短弧/剪 tip 等）后都会重跑。

#### 端点分类与剪 tip（asg_is_utg_end / asg_extend / asg_cut_tip）

`asg_is_utg_end` 从顶点 v 的补链 `v^1` 看出度（排除 del 弧），把 v 分成：

| 常量 | 含义 | 处理 |
| :--- | :--- | :--- |
| `ASG_ET_TIP` | 出度为 0（死端） | 若延伸不超过 max_ext 条 read 则整段删除 |
| `ASG_ET_MULTI_OUT` | 出度 >1（分歧点） | unitig 端点 |
| `ASG_ET_MULTI_NEI` | 出度 1 但后继入度 ≠1 | unitig 端点 |
| `ASG_ET_MERGEABLE` | 出度 1 且后继入度 =1 | 可继续延伸 |

`asg_extend` 沿可延伸链走最多 `max_ext`（默认 4）步，记录经过的
`(顶点,弧长)`；`asg_cut_tip` 对每个 tip 检查延伸终点：若仍停在 tip 类
（即整条链短），`asg_seq_del` 删除链上全部 read。**删除 read 会把其两条链的
所有关联弧也对称删除**——这是"短 tip 修剪"的实现。

#### 气泡压缩（asg_pop_bubble）

`asg_bub_pop1` 从出度 ≥2 的 v0 出发做 Kahn 式拓扑游走（论文 Algorithm 6）：
维护每顶点的最短距离 d、最优父顶点 p 与 read 计数 c，`r` 记录未访问的入边
数；遇 `w==v0`（成环）或 `d+l > max_dist`（气泡超过 50kb）即放弃。当
`S` 只剩一个顶点且无挂起顶点时认为找到气泡汇合点，`asg_bub_backtrack`
沿最优父链回溯：非最优路径的顶点/弧全部 del，最优路径恢复。
**优化标准**：read 计数 c 最大者优先（等值比距离 d 更远者优先）——
即"多数 reads 走的那条路径"。

#### 短 overlap 移除（asg_arc_del_short）

对每个顶点 v，弧已按 ol 降序排列；以最长弧 `av[0].ol` 为基准，
`thres = av[0].ol * drop_ratio`，把 ol < thres 的弧全部 del。主流程跑
`n_rounds+1` 轮，阈值从 `min_ovlp_drop_ratio=0.5` 线性升到
`max_ovlp_drop_ratio=0.7`（每轮若删了东西就补一轮 tip/bubble），最后
`final_ovlp_drop_ratio=0.8` 再激进一轮。论文说明：传递归约后仍存在的
短重叠多半是重复区伪弧，删之；代价是小概率误删真实重叠导致缺口。

#### 短内部序列与小双向环（asg_cut_internal / asg_cut_biloop）

`asg_cut_internal`：两端都是 `MULTI_NEI` 且延伸 ≤max_ext 条的短内部链整段
删除（两头都接大结构、自己又短的中间序列）。`asg_cut_biloop`：识别
`v→...→x, w→v, w→x` 的菱形小环（ov = w→v 重叠、ox = w→x 重叠），删掉
较短的那条侧边，保留较长者。

### 3.5 unitig 生成（asm.c）

#### ma_ug_gen：双向延伸

对每个未标记顶点 v：先沿出边 forward 延伸（要求当前顶点出度=1 且下一顶点
入度=1，即 `MERGEABLE` 语义），弧入队 `kdq`；若回到 v 且队列非空 → 环形
unitig（`circ=1`，start/end 置 `UINT32_MAX`，跳过 backward）；否则补上终点
read 全长，再 backward 从 v 的反向延伸。mark 数组保证每个顶点只属于一个
unitig。unitig 间弧重连：原弧的 `u`/`v` 端点映射到所属 unitig 的
`end`/`start` 链，`l = unitig.len - ol`（新弧剩余长度），`ol` 保留。

#### ma_ug_seq：拼序列

把每个 unitig 的 read 片段表（`utg_intv_t`：unitig id、方向 ori、起始偏移、
长度）建索引，然后流式读 FASTA/FASTQ（gzip 透明）：按 `sub` 区间先切 read，
正向直接拷贝、反向按 `comp_tab` 逐碱基互补翻转（非 ACGT → 'N'）填入
unitig 序列。unitig 长度预分配并以 'N' 初始化（不完整覆盖处以 N 兜底，
但正常流程每个碱基都会被某个 read 覆盖）。

#### GFA 输出

| 行 | 含义 |
| :--- | :--- |
| `S` | unitig 段（`utg000001l/c`，circ 时尾部加 c），无 `-f` 时序列为 `*` |
| `L` | unitig 间连接（`SD:i:` 为剩余长度），circ 额外输出自身 0M 自环 |
| `a` | **非标准 GFA 行**：unitig 中某区间取自哪条 read 的哪段（golden path 注释） |
| `x` | 非标准摘要行：长度、read 数、两端链、起始/终止 read 坐标 |

`-p bed` / `-p paf` / `-p sg` 分别输出 read 好区间 / 过滤后映射 / 未合并的
read 级 string graph。

## 4. 参数与默认值

`ma_opt_init`（common.c）实际默认值：

| 参数 | CLI | 默认 | 作用 |
| :--- | :--- | :--- | :--- |
| `min_span` | `-s` | **2000**（man 写 1000，版本漂移，以代码为准） | 映射最短长度；默认即 `min_ovlp` |
| `min_match` | `-m` | 100 | col10 最少匹配碱基 |
| `min_dp` | `-c` | 3 | 覆盖度阈值（`-R` 时建议降到 2） |
| `min_iden` | `-i` | 0.05 | 选择阶段 col10/col11 最低比例 |
| `max_hang` | `-h` | 1000 | 最大悬垂长度 |
| `int_frac` | `-I` | 0.8 | 内段/（内段+悬垂）最低比例 |
| `min_ovlp` | `-o` | =min_span | 最小重叠长度 |
| `gap_fuzz` | `-g` | 1000 | 传递归约容差 |
| `n_rounds` | `-n` | 3 轮（代码 `opt.n_rounds+1`，初始 2） | 短 overlap 移除轮数 |
| `bub_dist` | `-d` | 50000 | 气泡最大探测距离 |
| `max_ext` | `-e` | 4 | "短"unitig 的 read 数阈值 |
| `min/max_ovlp_drop_ratio` | `-r` | 0.5/0.7 | 短 overlap 移除阈值区间 |
| `final_ovlp_drop_ratio` | `-F` | 0.8 | 最终激进阈值 |

`-b`（双向弧已在输入中）、`-1`/`-2`（跳过某遍选择）、`-R`（双 pass 预删
contained）、`-S`（stage 调试）、`-f`（read 序列文件）、`-p`（输出格式）、
`-B` 已废弃（兼容旧行为）。

## 5. 对 anchr 的关联与启示

### 5.1 string graph 实证参考（最近调研的落点）

miniasm 是 Myers 2005 string graph 的**最简实证**：`asg_arc_del_trans` 注释
直指 Myers 2005，README 的四步流程（read 选择 → string graph → tip/弱重叠/
气泡清理 → 合并 unitig）就是论文方法学。之前调研的三个候选方向里，前两个
（Myers 式传递归约、miniasm 式 tip/bubble 清理）都能在这里找到现成 C 参考：

- anchr `libs/olc/layout.rs` 目前用**互惠 best edge** 替代传递归约、不做气泡
  清理（unitig 层无平行路径，裁定过"不引入平行路径选哪条"的启发式）；
- **自家先例**：旧 Dazzler 流水线的 `dazz layout`（`~/Scripts/App-Dazz`，
  `lib/App/Dazz/Command/layout.pm` + `Common.pm::transitive_reduction`）
  就实现过一版 string graph：anchor 图 + Myers 式传递归约 + 拓扑排序
  线性化，用于老流程 fill/glue 的 gap 填充（见 [anchr-legacy-pipeline.md]
  (anchr-legacy-pipeline.md) §2.7）。其归约是**纯 reachability 迭代删边**
  （对出度 ≥2 的 v，若 s[i] 可达 s[j] 则删 v→s[j]，循环至不动点），无
  miniasm 的长度预算/对称性维护，思路同源但更朴素；
- 若将来 unitig 层也要处理重复/残留分支，miniasm 的 `asg_is_utg_end` 端点
  分类 + `asg_extend` + 双向延伸是比 canu bogart 更小的实现骨架；
- `asg_arc_del_trans` 的 mark 三态 + 排序提前退出写法可直接翻译成 Rust
  （petgraph 无此算法，但 asg 的 arc 数组+idx 布局在 Rust 侧可用 `Vec` +
  起点分组实现）。

### 5.2 与 anchr 设计取向的差异（勿照搬）

| 维度 | miniasm | anchr |
| :--- | :--- | :--- |
| 输入 | 高噪声长读（PacBio/ONT，~15% 错误），minimap 近似映射 | 精确 unitig（DBG 固实 k-mer，无错误），overlap 全精确 |
| overlap 几何 | overhang/containment/int_frac 启发式容错 | 精确 dovetail 匹配，无错误模型 |
| read 选择 | 两遍覆盖度 + contained 移除 | `asm layout` 用 best-edge + 覆盖度证据，contained 命令已废弃 |
| consensus | 无（错误率同 reads） | `asm cns` 精确缝合（unitig 精确性下足够） |
| 输出 | GFA + 非标准 a/x 行 | FASTA + 路径表 |
| 并行 | 单线程 | rayon |

关键启示：miniasm 的启发式全部是为**噪声**服务的（`max_hang`、`int_frac`、
`gap_fuzz`、bubble pop 的"多数 read 投票"）；anchr unitig 层没有噪声，直接
照搬只会引入误删/复杂度。真正值得借鉴的是**图结构本身**（双向顶点编码、
del 软删除 + cleanup 硬删、弧按长度排序后的线性扫描）与 **unitig 合并的
双向延伸框架**。

### 5.3 其它可复用点

- **`-S` stage 分阶段开关**：调试图清洗各步影响的好设计（anchr 的 asm 命令
  暂无等价物）；
- **GFA 输出语义**：`a` 行（unitig←read 映射注释）对回溯源很有用，anchr 的
  `asm layout` 路径表功能类似；
- **`-R` 双 pass 内存优化**：与 pgr 侧"分批打包/块级去重"同思路——先流式
  筛掉大头，再加载剩余，是长读数据内存控制的通用模式；
- **misc/ 转换脚本**：`da2paf.pl`（Dazz DB → PAF）、`mhap2paf.pl`（MHAP →
  PAF）、`wt2paf.pl`（wgs 的 .ovl → PAF）——若将来要做旧格式兼容可参考，
  现在无需求。

### 5.4 局限（记录以防误用）

- 重复/节段重复长于 read 时必然塌缩（README 明示，无纠错无法修）；
- 无 consensus，unitig 碱基错误率 = reads，需外部抛光；
- 只处理"长 read 高覆盖细菌/线虫"类数据，低覆盖与宏基因组未验证；
- `min_span` 代码默认（2000）与 man 文档（1000）不一致，使用/移植时以代码
  `ma_opt_init` 为准。
