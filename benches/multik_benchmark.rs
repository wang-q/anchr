//! Benchmarks for `anchr asm multik` (multi-k iterative assembly) on the
//! BBTools Lambda 20k-read paired dataset: the full multi-k iteration over
//! a 31..81 ladder. Kept small so it runs in CI; the G37/MG1655 real-data
//! timing comparison lives in `scripts/asm-gate.sh` smoke/single.

use anchr::libs::asm::multik::{assemble_multik, MultikOptions};
use criterion::{black_box, criterion_group, criterion_main, Criterion};
use std::sync::OnceLock;

const R1: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/bbtools/Lambda/R1.fq.gz");
const R2: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/bbtools/Lambda/R2.fq.gz");

fn infiles() -> &'static [String] {
    static INFILES: OnceLock<Vec<String>> = OnceLock::new();
    INFILES.get_or_init(|| vec![R1.to_string(), R2.to_string()])
}

fn bench_multik(c: &mut Criterion) {
    let mut group = c.benchmark_group("multik");
    group.sample_size(10);
    group.bench_function("assemble_multik_k31_41_61_81_lambda20k", |b| {
        let opts = MultikOptions {
            ks: vec![31, 41, 61, 81],
            parallel: 4,
            ..MultikOptions::default()
        };
        b.iter(|| {
            let out = assemble_multik(infiles(), &opts).unwrap();
            black_box(out.len())
        })
    });
    group.finish();
}

criterion_group!(benches, bench_multik);
criterion_main!(benches);
