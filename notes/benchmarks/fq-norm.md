# `fq norm` 端到端基准

> 2026-08-24。`benches/fq_norm_benchmark.rs`：BBTools Lambda 20k reads
> 配对（`tests/bbtools/Lambda/R1.fq.gz` + `R2.fq.gz`），in-memory 路径
> （k=31、min=3、默认内存上限），release criterion sample_size=10。

| 项 | 耗时 |
| :--- | :--- |
| norm_lambda_20k_k31_min3（建表 + 逐 read 打分 + 输出） | ~357 ms |

## 说明

- 本基准覆盖 `score_cov` 分位数选择优化（2026-08-24，全排序 →
  `select_nth_unstable`）后的端到端基线；`score_cov` 本身的微基准
  （`/tmp/select_vs_sort.rs`）显示选择算法比全排序快 26%（120 u32）/
  35%（300）/ 60%（1000）。
- 语义保证：`score_cov_select_matches_sort` 单测（9 种长度 × 200 轮随机
  对拍）与排序版逐字段一致；norm 的 in-memory/external 字节一致测试通过。
- norm 整体耗时由 k-mer 表构建（radix 排序）主导，scoring 占比小；
  基准用于未来改动的对照，不做常驻性能断言。
