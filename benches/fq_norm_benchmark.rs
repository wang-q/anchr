//! Benchmarks for `anchr fq norm` on the BBTools Lambda 20k-read paired
//! dataset: the full in-memory k-mer table build + read scoring pipeline.

use anchr::libs::fq::norm::{norm, NormOptions};
use criterion::{black_box, criterion_group, criterion_main, Criterion};
use std::sync::OnceLock;

const R1: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/bbtools/Lambda/R1.fq.gz");
const R2: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/bbtools/Lambda/R2.fq.gz");

fn infiles() -> &'static [String] {
    static INFILES: OnceLock<Vec<String>> = OnceLock::new();
    INFILES.get_or_init(|| vec![R1.to_string(), R2.to_string()])
}

fn bench_norm(c: &mut Criterion) {
    let mut group = c.benchmark_group("fq_norm");
    group.sample_size(10);
    group.bench_function("norm_lambda_20k_k31_min3", |b| {
        let opts = NormOptions {
            k: 31,
            min_depth: 3,
            mem: None,
        };
        b.iter(|| {
            let mut out = Vec::new();
            norm(infiles(), &mut out, &opts, 8).unwrap();
            black_box(out.len())
        })
    });
    group.finish();
}

criterion_group!(benches, bench_norm);
criterion_main!(benches);
