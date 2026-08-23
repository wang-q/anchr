# `fq merge` / `fq trim-qual` 端到端基准

> 2026-08-24。`benches/fq_merge_trim_benchmark.rs`：BBTools Lambda 20k reads
> 配对（`tests/bbtools/Lambda/R1.fq.gz` + `R2.fq.gz`），默认命令参数
> （merge = `Preset::Normal`；trim-qual = qual 20 / length 20 / sliding /
> auto 质量编码 / 无 poly-G），release criterion sample_size=10。

| 项 | 耗时 |
| :--- | :--- |
| merge_lambda_20k_normal | ~332 ms |
| trim_qual_lambda_20k_default | ~21.5 ms |

## 说明

- 两命令均为流式处理（merge 单遍 overlap 合并 + 输出；trim-qual 单遍
  质量修剪 + 输出），耗时以 I/O + 逐 read 算法为主。
- 基准用于未来改动的对照；无性能断言。
