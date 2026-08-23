# anchr 待办

> 仅保留 actionable 待办；历史结论、已完成项与细节见各 design/benchmark/
> audit 文档（索引见 `project-understanding.md`；2026-08-15 会话交接见
> `design/asm-olc.md` §15；明确不做清单见 `project-understanding.md` §6.4
> 与 `design/pgr-tasks.md` §3）。

## 挂账 / 待决

- **分层门禁维护**：`scripts/asm-gate.sh` 四层门禁（L1 golden 字节级 /
  L2 count/N50/RSS 趋势 / L3 quast mis=0 硬红线）。设计、基线、判据与
  维护点见 `scripts/asm_gate.md`——L1 golden 有意变化用 `smoke --write`
  复捕；L3 并发数用 `L3_JOBS` 控制。
- **pgr rev 更新流程**：pgr 基础 API 变更 → 显式 bump Cargo.toml rev →
  smoke/single 门禁；发布/CI 前确认 `.cargo/config.toml` 本地 patch 未
  掩盖"发布版 rev 与本地版"差异（`project-understanding.md` §8.1）。pgr
  侧任务清单见 `design/pgr-tasks.md`（2026-08-24 已全部收敛：1.2/1.5/1.7
  完成、1.1 按数据关闭、1.4/1.6 挂起）。

## 待验证 / 等数据到位

- 真实宏基因组/长读（决定拆分合并路线定位）：multik tip/weak_link 价值、
  `asm olc` 四命令端到端、anchor 补洞（老流程 fill）+ others 输出、
  megahit low depth/本地组装与 SKESA SNP 簇变体优先级
  （`megahit.md` §8、`skesa.md` §7.2）、SAM 内存化评估（`asm-olc.md` §14.6）。
- `fq merge` 嵌合 reads（暂不修；机制与取舍见 `fq-merge-replace.md` §9：
  短读 merge 无法区分重复序列重叠与真实 insert 重叠，由 multik 图防御
  兜底，merge 保留 N50 +54%）——真实宏基因组/长读数据到位后重审。
- multik `--parallel` 扩展性复测、`--min-count-extend` 调参
  （`asm-multik.md` §7）。
- multik 防 misassembly：bridge 探针长度/阈值调参、<500 bp 碎片输出策略
  （`asm-multik.md` §9）。
- `asm cns` contain 吸收（`asm-olc.md` §14.3-3/§S3：列投票去冗余同时保留
  覆盖证据）。
- `asm olc` 参数验证：overlap 少量错配、不同 k unitig 冗余去重、repeat
  breaking 覆盖度阈值（`references/canu.md` §8）。
- unitig 层剪 tip：判据 = 死端 + 跨组无支持（非 miniasm 式长度判据），
  真实宏基因组数据到位后 A/B；string graph 传递归约速度影响原型实测见
  `design/asm-olc.md` §16.3。
- 560 bp 碎片 mis 覆盖度门槛（`asm-olc.md` §14.3，`--min-contig-len 1000`
  可滤，可选）。

## 技术债

- golden 数据体积：`tests/bbtools/Lambda/` 约 13 MB，可考虑外部数据源或
  生成脚本。
- 外部工具依赖：流程命令依赖 bwa/picard/quast 等外部工具（PATH），测试
  缺失时跳过可能掩盖回归（`project-understanding.md` §8.3）；dazzler/hnsm
  已随流水线废弃（§7.1）。
