# `anchr asm map`：完美匹配 reads 映射（anchors 流程 bbmap 替代，设计）

> 2026-08-11。目标：替代 anchr `anchors.tera.sh` 中的 `bbwrap.sh`
> `perfectmode maxindel=0 strictmaxindel` 调用。需求 = **exact string
> match**（read 整条完美匹配参考，无错配、无 gap），不是完整比对器。

## 1. 需求来源（anchors.tera.sh，已核对本地 anchr 模板）

```bash
bbwrap.sh maxindel=0 strictmaxindel perfectmode \
    threads=... ambiguous=all nodisk append \
    ref=UT.fasta in=R1,R2 \
    outm=mapped.sam outu=unmapped.sam basecov=basecov.txt
```

下游实际只用：

1. `mapped.sam` / `unmapped.sam`——`wc -l` 算 mapped 比例，随即删除；
2. `basecov.txt`（`RefName Pos Coverage` 三列，Pos 0-based）——按覆盖度
   中位数/MAD 找正常覆盖区间 → spanr fill/excise → anchor 区域 → 从
   UT.fasta 切出锚定序列。

BBTools 源码确认 `perfectmode` 语义（`AbstractMapThread.java:1371`
`maxMismatches=0`；`BBMap.java setPerfectMode` `MINIMUM_ALIGNMENT_SCORE_RATIO=1.0`；
`maxindel=0 strictmaxindel` 禁 indel）→ read 必须与参考某位置整条一致。

**2026-08-11 更新**：basecov 不再由 `anchr asm map` 在内存里累计，改为从
mapped SAM 派生（`anchr sam to-rg` → `pgr rg coverage`）。理由：职责分离
（map 只出 SAM），覆盖度从产物推导与内存累计数学等价（完美匹配 CIGAR
恒为 `L M`，正/反链都只是一个区间，重复区域的 ambiguous=all 每个 hit 一
条记录，两侧语义自动一致），且省掉 map 内 4 B/bp 的 AtomicU32 数组。
模板侧的两个消费者都能用 rg/runlist 组合表达：median/MAD 对 detailed
JSON 按层加权；covered 区域 = `pgr rg coverage -d` → `pgr runlist some`（lower..upper
层名）→ `pgr runlist combine --op union`。

## 2. 算法

### 2.1 参考索引（一次构建）

- 输入：UT.fasta（组装结果，通常 Mb 级）。
- 对每个 k-mer 窗口（默认 k=31，`--kmer`，上限 64 = u128 key）用
  `pgr::libs::kmer::canonical_keys` 收集 canonical key + 位置。
- 记录 `(key, contig_id, pos)`，按 key 排序（`pgr::libs::ds::radix_sort_u128`
  Myers American-flag），key 相同的候选位置连续 → 二分查找区间。
- 不需要存 strand：验证阶段同时比较 read 与其 rc。

### 2.2 read 匹配（rayon 并行，逐 read 独立）

1. read 长度 < k → 直接 unmapped（完美匹配语义下无解）。
2. 种子 = read 首 k-mer 的 canonical key（完美匹配时必在索引中；
   其 canonical 与 read 实际匹配位置的 canonical 相同，正/反链皆然）。
3. 对索引中该 key 的全部候选位置 `(cid, pos)`（重复区域多候选，
   `ambiguous=all` 语义）：
   - `pos + L <= contig.len()` 且 `contig[pos..pos+L] == read` → forward；
   - 或 `contig[pos..pos+L] == rc(read)`（rc 只算一次）→ reverse。
4. 收集全部通过验证的位置 → mapped（可能多个）；全失败 → unmapped。

### 2.3 流式处理与 SAM 头

- reads 按 100k 条分块读入（有界内存），每块 rayon 并行匹配后按输入序
  写出。
- `--outm`/`--outu` 都写相同的 SAM 头（bbmap 的 outm/outu 共享
  `useSharedHeader`，头对称保证模板 `wc -l` 比例不偏）。

### 2.4 输出

- **SAM**：标准头（`@HD` + 每个 contig 的 `@SQ`，与 bbmap 一致，模板
  `wc -l` 行为接近原版）；mapped 行 FLAG 0/16、POS 1-based、CIGAR
  `L M`、MAPQ 255；unmapped 行 FLAG 4、`*`/0。按输入 read 顺序输出。

### 2.5 覆盖度派生（组合管道，不在 map 内）

```
anchr asm map UT.fasta R1.fq.gz R2.fq.gz --outm mapped.sam --outu unmapped.sam
anchr sam to-rg mapped.sam > mapped.rg        # 每条 mapped 记录一行 chr:start-end
pgr rg coverage mapped.rg -m 2 -o cov.json   # 逐位深度（runlist JSON）
```

- `anchr sam to-rg`：跳过 `@` 头与 unmapped（FLAG 0x4 / RNAME `*` / POS 0）；
  CIGAR 的 M/D/N/=/X 计入跨度，I/S/H/P 不计（本命令只产出 `L M`，
  解析器按通用 SAM 写）。
- **读取基于 noodles-sam 0.81**（2026-08-11）：`libs/fmt/sam.rs`（anchr 业务）
  改用 noodles 流式 Reader/Record，`to_ranges` 签名与输出契约不变（strict
  报错信息改为 `malformed SAM record: ...`）。版本配套：sam 0.81 ↔
  noodles-core 0.18 ↔ gff 0.54（同一发行列车）。
- **写出仍手写**（2026-08-11 记录）：试过把 map 的 SAM 写出换成 noodles
  Writer，合成名字逐字节一致，但 **noodles 的 `@SQ`/RNAME 写入器强制比
  SAM 规范更严的字符集**（拒绝 `,` 等），而我们刻意保留 bbmap 兼容的
  "整行头字段当 refname"（`contig_0,len=4258,...`）。若 sanitize 名字，
  下游 `ut.chr.sizes` 等按 RefName 匹配的环节会断。**结论：写出保持
  手写**；将来做配对模式（TLEN/配对位）时需先定 refname 策略
  （要么全链路 sanitize，要么继续原始写出），再决定是否迁移 Writer。
- `pgr rg coverage -d`（detailed）输出"每深度一层"的 runlist JSON；模板的
  median/MAD 按层加权（run 长度 × 深度），covered 区域 = 层名在
  [lower, upper] 的层 `pgr runlist some` + `pgr runlist combine --op union`。
- 内存画像：map 内零覆盖度内存；rg 侧事件数组约 32 B/read，与参考大小
  无关（与原来的 4 B/bp 恰好相反，锚定场景两者都只是几十~几百 MB）。
- 代价：mapped SAM 必须保留并重读一遍（模板本来就要 cat 一次数行数，
  可合并）。百万级 reads 时是秒级 I/O，可接受。

### 2.6 配对模式与插入片段直方图（2026-08-12，anchr 2_insert_size）

`2_insert_size.tera.sh` 的两个 bbmap 调用（tadpole/ genome 参考）都只是
为了插入片段直方图（reformat ihist + Picard 交叉验证）。结论：**完美匹配
对足够估计插入长度分布**（测序错误与插入长度独立，完美子集无偏；Lambda
40k reads 双端完美率 ~75%，样本量充足），不需要完整比对器。

- `anchr asm map --paired`：R1/R2 成对处理（要求恰好 2 个 reads 文件），双端
  都完美匹配才算 mapped pair；SAM 写配对位（0x1/0x2/0x40/0x80 + 链向）、
  RNEXT/PNEXT、signed TLEN（proper FR = 同参考 + 异链 + 相向，insert =
  右端 - 左端 + 1）。**一端的 hit 取第一个**（(cid,pos) 序，确定性）。
  对含一个 unmapped 端的 pair，整对写 outu（mapped pair 才进 outm，保证
  outm 里每对都完整，Picard/iHist 可直接消费）。`--max-reads` = bbmap
  `reads=`（按记录数计，pair 算 2），模板 `reads={{opt.reads}}` 直接映射。
- `anchr sam ihist`（`libs/fmt/sam.rs`，anchr 业务，noodles 解析）：按规范化名字
  （首个空白 token，去尾部 `/1` `/2`）分组配对，proper FR pair 计插入
  长度；输出 reformat ihist 文本格式（`#Mean/#Median/#Mode/#STDev/
  #PercentOfPairs` + `#InsertSize\tCount`，golden `merge.ihist*.txt`
  同款）。中位数 = 下中位（`sorted[(n-1)/2]`，golden 10 值取第 5 个
  一致）；众数 = 最高频、并列取最小（golden 全 1 时取 158 为 BBTools 特例，
  本命令不模拟）；STDev = 总体标准差（golden 34.218 验证一致）。
  `#PercentOfPairs` = 贡献 pair / 输入 SAM 内 pair 总数（喂 outm 时为
  "mapped pair 中 proper 的比例"，口径与 bbmap 不同但仅作报告）。
- **统计口径提醒**：tadpole 分支 bbmap 是默认模式（允许错配），完美匹配
  下的 `PercentOfPairs` 会低；均值/中位数/STDev 不受影响（无偏子样本）。
  `statInsertSize.tsv` 仅报告用途（全仓库无下游消费者，已核实）。

## 3. 命令形状

```
anchr asm map [OPTIONS] <ref.fa> <reads.fq...>
  -k, --kmer <int>      种子 k-mer 长度，默认 31，上限 64
  --outm <file>         完美匹配 reads 的 SAM（mapped.sam 兼容）
  --outu <file>         未匹配 reads 的 SAM（unmapped.sam 兼容）
  -p, --parallel <int>  真实并行（rayon，与 assemble 的单线程确定性不同）

anchr sam to-rg [OPTIONS] <infile>           # SAM → .rg（stdin 可用）
```

- reads 接受 1+ 个文件（R1/R2 或多个单端文件），FASTQ 或 FASTA。
- 输出按 read 顺序确定（并行分块收集后按序写出），跨运行逐字节一致。
- 覆盖度走 §2.5 的组合管道，map 不再有 `--basecov`。

## 4. 验证

### 4.1 真实数据自一致性验证（2026-08-12）

MG1655 参考（`tests/genome/mg1655.fa.gz`）× 1M 纠错 reads（anchr
`pe.cor.fa` 采样，`/tmp/pe500k.fa`，313–347 bp）：

* 完美贴回 505,305/1,000,000（50.5%），539,045 hits（1.5% 多映射）；
* **mapped reads 坐标抽查 10/10 与参考区间逐碱基一致**（含反向链）；
* mapped 子集平均覆盖 38.4×（`anchr sam to-rg` + `pgr rg coverage` 剖面正常）；
* 50% 贴回率解释：`anchr asm map` 是完美匹配，任何残余错误（纠错 reads 仍有
  ~1% 错误）都导致未贴回——anchr 自身 bwa 容错映射 mosdepth 271× 佐证
  reads 确实来自该参考（见 `3_bwa/R.mosdepth.summary.txt`）。工具行为
  符合设计；bbmap 黑盒对照因本机 Java 配对读 gz 失败暂缓。

- 合成参考 + reads：
  - 精确正向/反向匹配 → mapped，位置/方向正确；
  - 1 个错配 / 1 个 gap → unmapped（完美语义）；
  - 重复区域 read → 多个 mapped 记录（ambiguous=all）；
  - read 长度 < k → unmapped。
- Lambda 数据 sanity：mapped 比例合理、确定性（两次运行逐字节一致）、
  `anchr sam to-rg` → `pgr rg coverage` 的深度与 mapped SAM 一致（合成测试：两条
  50 bp read 重叠 40 bp → `pgr rg coverage -m 2` 输出恰为 `21-60`）。
- 与 bbmap 黑盒对照暂不做（本机 Java 配对读 gz 失败；语义由 perfectmode
  源码 + 合成测试锚定）。

## 5. 不做

- 错配/gap 比对、MAPQ 模型（完美匹配的 `--paired` 已实现，见 §2.6；
  通用容错比对器仍属独立项，暂不做）。
- 种子多策略（首 k-mer 已充分：完美匹配下任意 k-mer 必命中）。
- SAM/BAM 排序、bam 输出（模板只要计数 + 派生覆盖度）。

## 6. 基准与优化评估（2026-08-11）

`benches/asm_map_benchmark.rs`（Lambda 2k reads 对 tadpole contig golden，
release）基线：

| 项 | 耗时 |
|---|---|
| build_index（67 contigs 参考） | ~1 ms |
| map 2k reads（无输出） | ~4 ms |

2026-08-11：basecov 已整体移出 map（见 §1 更新），不再有内存累计的
优化议题；派生管道的额外成本是重读一遍 mapped SAM（§2.5）。

## 7. minibwa 借鉴评估（2026-08-24）

对照 [references/minibwa.md](references/minibwa.md)（lh3/minibwa 0.7-r424
源码分析）对本命令的评估。**核心判断：minibwa 是通用容错比对器
（bwa-mem × minimap2），本命令是完美匹配专用命令（bbmap perfectmode 替代），
语义不同，不整套照搬。**

### 7.1 已采纳（2026-08-24 实施）

1. **MAPQ 细化**：唯一 hit → 255；多 hit（ambiguous）→ 0。SAM 规范推荐，
   对 `sam ihist`/Picard 等下游友好；覆盖度管道不消费 MAPQ，无影响。

**批量 seed 查询：评估后回退，不采纳**。实现 `query_ranges`（块内所有 read 的
首 k-mer canonical key 排序后对索引 keys 归并扫描）后 A/B 实测退化：

| 场景 | 二分（HEAD） | 批量归并 | 差异 |
| :--- | :--- | :--- | :--- |
| criterion 2k reads（Lambda contigs） | 5.92 ms | 7.02 ms | +19% |
| CLI 200k reads（单端，release） | 0.20 s | 0.29 s | +45% |

原因：批量版需要排序全部 queries（O(M log M) 的 Kmer 内存移动，200k 时
~47 ms），而索引二分是 O(M log N) 且无内存移动；当 N（参考 keys，~46k）远小于
M（reads）时归并扫描的 O(N+M) 优势被排序开销吞掉。单测显示归并扫描本身
（相同 key 分组、边界处理）正确，但性能不达标——按基准纪律回退到逐 read
二分，仅保留 MAPQ 细化。

### 7.2 将来容错比对器的路线图（暂不做，独立项）

若启动"通用容错比对器"，minibwa 是现成范本，但**不需要 FM-index/SMEM/BWT**
（那是为变长 seed 灵敏度，工程量高一个量级；组装场景低错误率 reads 用定长
k-mer + 现有 MapIndex 即可）：

- 线性 chaining（`mb_lchain_dp`）：f/p/v DP + max_iter/max_skip + 回溯，
  变长 seed 计分 `min(len, span) - gap_pen`，比 bwa 树状简单；
- 分区 DP（`mb_align1`）：锚点间局部 DP（左/右延伸 + gap 填充 + Z-drop
  截断），非全长 SW；
- `mb_ungap`：7-mer + Hough 式对角线投票，候选多时廉价预筛；
- PE rescue（`mb_matesw`）：一端失败时到伙伴 ±insert 区间重找（insert
  分布已由 `sam ihist` 支持）。

### 7.3 明确不照搬

- 批量 SMEM 状态机 + prefetch：为 SMEM 提速 ~2.5×，复杂度高；本命令性能
  非瓶颈，照搬属过度设计。
- 高重复区"减少努力"（frac_high 惩罚）：与 ambiguous=all 语义冲突
  （anchors 覆盖度依赖全报），只能做成可选开关，不能改默认。
- 重复区降级导致的精度取舍：对变体检测成立，对覆盖度统计不成立——覆盖度
  必须全报。
