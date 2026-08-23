//! Benchmarks for `anchr fq merge` and `anchr fq trim-qual` on the BBTools
//! Lambda 20k-read paired dataset (default command parameter sets).

use anchr::libs::fq::merge::{merge, MergeOptions, Preset};
use anchr::libs::fq::trim::{run_paired, Method, QualityBase, TrimOptions};
use criterion::{black_box, criterion_group, criterion_main, Criterion};
use std::sync::OnceLock;

const R1: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/bbtools/Lambda/R1.fq.gz");
const R2: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/bbtools/Lambda/R2.fq.gz");

fn infiles() -> &'static [String] {
    static INFILES: OnceLock<Vec<String>> = OnceLock::new();
    INFILES.get_or_init(|| vec![R1.to_string(), R2.to_string()])
}

fn bench_merge(c: &mut Criterion) {
    let mut group = c.benchmark_group("fq_merge");
    group.sample_size(10);
    group.bench_function("merge_lambda_20k_normal", |b| {
        let opts = MergeOptions::from_preset(Preset::Normal);
        b.iter(|| {
            let mut out = Vec::new();
            let stats = merge(infiles(), &mut out, None, &opts).unwrap();
            black_box((out.len(), stats.insert_min))
        })
    });
    group.finish();
}

fn bench_trim(c: &mut Criterion) {
    let mut group = c.benchmark_group("fq_trim_qual");
    group.sample_size(10);
    group.bench_function("trim_qual_lambda_20k_default", |b| {
        let opts = TrimOptions {
            qual_threshold: 20.0,
            length_threshold: 20,
            method: Method::Sliding,
            no_fiveprime: false,
            quality_base: QualityBase::Auto,
            polyg_right: 0,
        };
        b.iter(|| {
            let mut out = Vec::new();
            run_paired(R1, R2, &mut out, None, None, &opts).unwrap();
            black_box(out.len())
        })
    });
    group.finish();
}

criterion_group!(benches, bench_merge, bench_trim);
criterion_main!(benches);
