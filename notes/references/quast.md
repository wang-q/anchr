# QUAST (5.2.0)：参考基因组组装质量评估与错装判定（源码 + 产物分析）

> 整理于 2026-08-24。源码为本机安装
> `/home/wangq/.cbp/lib/python3.11/site-packages/quast_libs/`（QUAST 5.2.0，
> Python + C；`quast.py --version` 与运行产物 `/tmp/bcer_full/9_quast/quast.log`
> 佐证），产物为 G37 全流程门禁 `/tmp/bcer_full/9_quast/`。关联：
> [asm-olc.md](../design/asm-olc.md)（"唯一保留外部组件：quast"）、
> [asm-multik.md](../design/asm-multik.md)（错装判定纪律：0 mis 红线、
> 重复区误报、环状参考）、[minimap2.md](minimap2.md)（QUAST 内部对齐器）。

## 1. 概况

QUAST 是组装质量评估工具：把 contig 对齐到参考基因组（默认 minimap2，
`quast_libs/minimap2`，可选 bwa），按对齐事件判定**错装（misassembly）**并统计
contig 数/N50/GC/错装数等。本项目把 quast 作为**错装判定唯一权威**（AGENTS.md
质量红线：全链 quast 对比 # misassemblies 必需为 0）。

运行方式（`templates/9_quast.tera.sh`）：

```bash
quast.py --threads {{ parallel }} --min-contig 100 \
    -R 1_genome/genome.fa <各组装 fasta...> --label ... -o 9_quast
```

quast.log 记录的生效参数：`min contig length: 100`、`min alignment length: 65`、
`min alignment IDY: 95.0`、`ambiguity: one`、`min local misassembly length: 200`、
`min extensive misassembly length: 1000`。

## 2. 处理流程

```
assemblies + reference
  ├─ 对齐：minimap2（asm5 类默认参数）→ contigs 坐标文件（.coords）
  ├─ 拆分：把每个 contig 的对齐按坐标拆成连续比对块（alignments）
  ├─ 每 contig 独立分析（analyze_contigs / analyze_misassemblies）：
  │    ├─ 相邻比对块 → is_misassembly 判定（§3）
  │    ├─ indel 统计（短/长 indel，阈值 5 / SPLIT_ALIGN 20）
  │    └─ 未比对区（unaligned）分类
  ├─ 汇总：basic_stats（长度/N50/GC）+ aligned_stats + misassemblies_report
  └─ 产物：report.tsv / misassemblies_report.txt / *.mis_contigs.fa 等
```

## 3. 错装判定核心（ca_utils/analyze_misassemblies.py）

### 3.1 判定公式

对 contig 上相邻两个比对块 `align1`、`align2`：

```python
distance_on_contig   = align2.start() - align1.end() - 1   # contig 上的间距
distance_on_reference = align2.start() - align1.end()      # 参考上的间距
inconsistency = distance_on_reference - distance_on_contig

# 错装条件（满足任一）：
#   1. align1.ref != align2.ref            → 跨参考（translocation）
#   2. abs(inconsistency) > extensive_misassembly_threshold (1000)
#                                          → extensive misassembly
#   3. strand1 != strand2                  → inversion
# 否则为 "regular local misassembly"（再与 local 阈值 200 比较）
```

`is_misassembly` 返回 `(True, aux_data)` 或 `(False, aux_data)`；错装类型后续
按 `inconsistency` 正负与链向细分（relocation 同参考 / translocation 跨参考 /
inversion 反链），`extensive`（>1000）与 `local`（200–1000）分开计数。

### 3.2 豁免与特例

- **scaffold gap**：`check_is_scaffold_gap`——同参考、同链、间距 ≤
  `scaffolds_gap_threshold` 且 contig 该区是 N → 不算错装。
- **已知 SV**：`--bed` 提供结构变异区间时 `check_sv` 豁免（translocation/
  inversion/relocation 与 SV 区间匹配则不算，含大缺失拼接）。
- **fragmented ref 假易位**：`is_fragmented_ref_fake_translocation`——参考
  本身片段化导致的两个参考片段交界，标记 Fake 不算。
- **环状参考/contig**：`is_cyclic` 时距离按环长取模（`distance_between_alignments`
  的 `cyclic_moment`），首尾重叠特判。
- **MGE**：`detect_potential_mge`——相邻两个同型小错装（≤阈值）可能是
  移动元件，报告时标注。

### 3.3 阈值（qconfig.py）

| 常量 | 值 | 含义 |
| :--- | :--- | :--- |
| `SHORT_INDEL_THRESHOLD` | 5 | 短/长 indel 分界 |
| `SPLIT_ALIGN_THRESHOLD` | 20 | 低一致性比对按 indel/错配拆分阈值 |
| `local_misassembly_min_length` | 200 | indel 与 local misassembly 分界 |
| `DEFAULT_EXT_MIS_SIZE` | 1000 | extensive misassembly 阈值 |
| `LARGE_EXTENSIVE_MIS_THRESHOLD` | 7000 | 大基因组（>3Gb）自动放宽 |
| 对齐过滤（默认） | 65 bp / IDY 95% | 过短或过低一致性对齐不计 |

## 4. 产物解读

- `report.tsv`：每列一个组装；`# misassemblies` 行 = relocation +
  translocation + inversion 总数（**质量门禁的 # misassemblies 即此行**）；
  `# local misassemblies` 单列；其余为 N50/总长/GC/错配/indel 等。
- `contigs_reports/<label>.mis_contigs.info`：每个错装 contig 一行：
  `Contig Total_length Unaligned_length Unaligned_type Unaligned_parts`
  （示例见 G37 merge_anchors：无错装时文件为空）。
- `contigs_reports/<label>.unaligned.info`：未比对部分分类
  （partial/fully/interspersed）。
- `misassemblies_report.txt/tsv`：按类型列出每个错装事件（contig、断点、
  参考坐标、类型）。
- `*.mis_contigs.fa`：错装 contig 的序列（用于人工复核）。
- `aligned_stats/`、`basic_stats/`：比对齐统计（identity、覆盖）。

## 5. 项目使用经验（错装判定纪律）

- **ground truth 以 quast 为准**：`asm-multik.md` 记录探针命中（L/R/CORE）曾
  误报 7 个 unitig 嵌合，quast 全链 0 mis——探针取自重复区会误报，间接证据
  不能替代权威判定。
- **重复区/环状参考的误报**：quast 对重复近等拷贝、环状首尾会报
  relocation/translocation，需人工核对 `mis_contigs.fa` 与
  `misassemblies_report.txt` 后再裁定；这正对应 §3.2 的环状/特判逻辑。
- **参数口径要固定**：AGENTS.md 要求 quast 对比参数与 `results/model_org.md`
  既有表格一致（`--min-contig`、`-m` 等），禁止随意变更导致纵向对比失效；
  本模板 `--min-contig 100`、`-R` 参考为 1_genome/genome.fa。
- **产物保留**：门禁运行目录（`/tmp/asm-gate-full-*/9_quast`）保留
  `report.tsv` 与 `mis_contigs.info`，结论性数字确认后追加进
  `results/model_org.md`。

## 6. 对 anchr 的启示

- quast 的错装判定可作为**自研校验器的语义基准**：`inconsistency` 公式、
  extensive/local 阈值、scaffold gap/SV/环状豁免都是可移植到 Rust 的规则；
  若将来 anchr 内嵌"错装自查"（如 multik 的 bridge 检查），判定口径应朝
  quast 收敛以便对照。
- 对齐层直接复用 minimap2 语义（65 bp / IDY 95 过滤）即可；不必自研。
