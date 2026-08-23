# anchr 待办

> 仅保留 actionable 待办；历史结论、已完成项与细节见各 design/benchmark/
> audit 文档（索引见 `project-understanding.md`；2026-08-15 会话交接见
> `design/asm-olc.md` §15；明确不做清单见
> `project-understanding.md` §6.4）。

## 待实现

- QUAST 口径：✅ 已完成（2026-08-24，`scripts/reads-identity.sh`：bwa
  回帖 → NM/CIGAR → identity%/errors-per-100kbp；G37 MR 链 reads→consensus
  28.0 vs reads→reference 217.8/100kbp，证明 mm 大头是真实参考差异；QUAST
  minimap 漏对齐短 contig 的口径已注明——`g37-megahit-spades.md` §7.1/§8）。

## 挂账 / 待决

- **分层门禁机制（2026-08-20 落地骨架，待持续维护）**：为堵住"单测测不到
  N50/内存/unitig 数量退化、全链 quast 又太慢只在合入前跑"的缺口，新增
  `scripts/asm-gate.sh` 四层门禁（baseline 在 `scripts/asm_gate.md`）：
  * L0 单测（正确性/零 panic，不动）；
  * L1 smoke（秒级）：G37 MRX40P000 整组 multik，与 golden-md5 字节级
    diff；
  * L2 single（~4 min）：G37 + MG1655 40x 组 multik→olc→extend，报
    count/N50/Total 趋势；
  * L3 full（小时级）：全链 quast，最终验收。
  判据：mis=硬红线（L3 quast 权威）；N50/内存/计数=软报告（避免误拦为
  修嵌合付小幅代价的合法改动）。**维护点**：L1 golden 有意变化用
  `smoke --write` 复捕；L2 已含 multik 峰值 RSS（/usr/bin/time -v）+
  N50/count 软阈值；L3 已端到端自动化（`full <g37|mg1655|dh5alpha>`，
  持久目录 `/tmp/asm-gate-full/<ds>` 复用已跑 anchor）。
- `fq merge` 嵌合 reads（暂不修；机制、失败方案与 merge/no-merge 取舍见
  `fq-merge-replace.md` §9）：短读 merge 无法区分重复序列重叠与真实 insert
  重叠，reads 层无信号，由 multik 图防御兜底；merge 保留（N50 +54%）；
  真实宏基因组/长读数据到位后重审。
- `tsv-sample` 固定 `--seed`：✅ 已完成（2026-08-24，`--static-seed` 加进
  2_quorum/2_merge/quorum 四处 shuffle 调用，anchor/merge 运行间确定性；
  暴露出的 dup 问题已修复，见 `asm-olc.md` §14.5.1）。
- **pgr 侧全量待办/已完成/明确不做清单见 `design/pgr-tasks.md`**（2026-08-23
  新增，含计数复用、supermer 质量门控、建表内存瞬时等）。
- pgr rev 更新流程 + `.cargo/config.toml` patch 发布差异
  （`project-understanding.md` §8.1）；
- pgr supermer 质量门控：✅ 已完成（pgr `359629f` 实现 + `d408920` 修复
  qual 分段 bug；anchr 已接入，FASTQ 去 direct 回退，字节一致验证通过，
  见 `pgr-tasks.md` §1.2）；✅ 转正评估完成（2026-08-23：FASTA 全面占优、
  原始 FASTQ 略慢但字节一致，`--supermer` 转正为默认计数器，
  `--no-supermer` 保留），见 `asm-unitig.md` §12.4；
- pgr 并行读 gz：明确不做（pgr 2026-08-09 用户裁定，见 `pgr-tasks.md` §3）；

## 待验证 / 等数据到位

- 真实宏基因组/长读（决定拆分合并路线定位）：multik tip/weak_link 价值、
  `asm olc` 四命令端到端、anchor 补洞（老流程 fill）+ others 输出、
  megahit low depth/本地组装与 SKESA SNP 簇变体优先级
  （`megahit.md` §8、`skesa.md` §7.2）、SAM 内存化评估（`asm-olc.md` §14.6）；
- multik `--parallel` 扩展性复测、`--min-count-extend` 调参
  （`asm-multik.md` §7）；
- multik 性能：~~计数复用（supermer+radix 仍 ~36%，最大头）~~（✅ 已按
  pgr `82d6bf6` 阶段 0 数据关闭：pack 仅 6–10%、stage-2 radix 无低成本
  路径，1.1 挂起，见 `pgr-tasks.md` §1.1）/
  internal_repeat_bridge_split 批量 + 批量排序 radix 化 + **内存优化**
  （reads 缓冲/表生命周期，对照 Bifrost 的 RSS 差距）——✅ pgr `cbcd691`
  supermer 建表瞬时压缩已落地：MG1655 all-masters 峰值 13.1→10.1 GB、
  wall 持平、输出字节一致（见 `pgr-tasks.md` §1.7）；
  ——2026-08-23 已落地 dfa 双窗口
  canonical、link is_solid 短路、prog 度数重算、probe_stats 条件化、
  median/分位 selection、**probe_stats + split_by_bridge 批量查询
  （MG1655 127→48 s，2.6×；表 >2M keys 自适应）**（Lambda -11.4%，
  G37 CPU -9%，输出字节级一致）；2026-08-23 晚临时打点定位 multik
  峰值阶段（替换 heaptrack：`heaptrack_inter` 解析三度 OOM 76–88 GB；
  打点工具提交前已移除）+ 两项减峰（单 master final probe 先建：
  MG1655 k31 3.4→3.1 GB；BUILD_WINDOW 3→2：G37 2.0→1.8 GB；均输出
  字节一致）；MG1655
  all-masters 峰值仍在 13.1 GB（k=81–128 建表瞬时 + 链并发 unitig
  表，L3 可用 `L3_JOBS=1` 串行规避），进一步需串行化链内计数或 pgr
  侧优化；2026-08-24 批量排序 radix 化落地（probe_stats/split_by_bridge
  quicksort → pgr `radix_sort_bytes_par`，MG1655 wall 48.3→46.1 s，
  -4.5%，输出字节一致）；internal_repeat_bridge_split 批量实测无收益
  已撤销（同节）；滚动窗口位置 hint（gallop）实测
  负优化已撤销、remove_unsupported 批量实测负优化已撤销（教训见
  `benchmarks/multik-complexity.md` 2026-08-23 节）；
- multik 防 misassembly：bridge 探针长度/阈值调参、<500 bp 碎片输出策略
  （`asm-multik.md` §9）；
- `asm cns` contain 吸收（`asm-olc.md` §14.3-3/§S3：列投票去冗余同时保留
  覆盖证据）；
- `asm olc` 参数验证：overlap 少量错配、不同 k unitig 冗余去重、repeat
  breaking 覆盖度阈值（`references/canu.md` §8）；
- gz/大输入回归：✅ 已完成（2026-08-23：gz 等价性 → golden 字节一致；
  L2 全链 count/N50/Total 与基线一致；G37 全量 gz FASTA 峰值 5.9 GB、
  原始 FASTQ gz 峰值 2.7 GB，见 `benchmarks/multik-complexity.md`）；
- 560 bp 碎片 mis 覆盖度门槛（`asm-olc.md` §14.3，`--min-contig-len 1000`
  可滤，可选）。

## 技术债

- golden 数据体积：`tests/bbtools/Lambda/` 约 13 MB，可考虑外部数据源或
  生成脚本；
- 外部工具依赖：流程命令依赖 bwa/picard/quast 等外部工具（PATH），测试
  缺失时跳过可能掩盖回归（`project-understanding.md` §8.3）；dazzler/hnsm
  已随流水线废弃（§7.1）。
