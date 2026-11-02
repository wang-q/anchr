# Anchr

[![Publish](https://github.com/wang-q/anchr/actions/workflows/publish.yml/badge.svg)](https://github.com/wang-q/anchr/actions)
[![Build](https://github.com/wang-q/anchr/actions/workflows/build.yml/badge.svg)](https://github.com/wang-q/anchr/actions)
[![Codecov](https://img.shields.io/codecov/c/github/wang-q/anchr/main.svg)](https://codecov.io/github/wang-q/anchr?branch=main)
[![Lines of code](https://tokei.rs/b1/github/wang-q/anchr?category=code)](https://github.com/wang-q/anchr)

Anchr - the **A**ssembler of **N**-free **CHR**omosomes

Anchr is a chromosome-scale assembly workflow and read-processing toolkit. It
provides FASTQ preprocessing, k-mer graph assembly, multi-k iterative assembly,
unitig OLC assembly, read mapping, and Bash workflow generation.

## Project status

The `main` branch contains substantial unreleased development after the
`v0.3.18` tag. The command groups and assembly pipeline documented here
reflect the current `main` branch. Release metadata still uses version
`0.3.18` until a new tag is prepared.

The current assembly direction is:

```text
FASTQ QC/cleaning
    -> per-coverage asm multik
    -> OLC (+ extend)
    -> anchor selection
    -> cross-sample OLC merge
    -> QUAST evaluation
```

## Install

```bash
cargo build --release
cargo install --path . --force
```

The `anchr` binary exposes the command groups listed below.

## Commands

```text
asm        Assembly and perfect-match read mapping
dep        Dependency checking and installation
ena        ENA metadata and download-manifest tools
fq         FASTQ manipulation and quality control
mergeread  Legacy Illumina paired-end merge workflow
quorum     Legacy read filtering workflow
sam        SAM range and insert-size tools
template   Bash workflow generation
trim       Legacy Illumina read-trimming workflow
```

### `anchr fq`

The `fq` group contains 16 commands:

`to-fa`, `clump`, `interleave`, `merge`, `norm`, `qc`, `range`, `sample`,
`split`, `clean`, `ec-kmer`, `ec-overlap`, `extend`, `filter`, `s-filter`,
and `trim-qual`.

Common uses:

```bash
# Run FastQC-compatible reads QC
anchr fq qc R1.fq.gz R2.fq.gz -o qc/

# Clean reads against adapters and artifacts
anchr fq clean R1.fq.gz R2.fq.gz -o clean.fq.gz

# Merge overlapping paired-end reads
anchr fq merge R1.fq.gz R2.fq.gz -o merged.fq.gz --outu unmerged.fq.gz

# Error-correct and normalize reads
anchr fq ec-kmer clean.fq.gz -o corrected.fq.gz
anchr fq norm corrected.fq.gz -o normalized.fq.gz
```

See [docs/fq.md](docs/fq.md) for the full command reference.

### `anchr asm`

The `asm` group contains 10 commands:

`anchor`, `contig`, `extend`, `unitig`, `ovlp`, `layout`, `cns`, `multik`,
`olc`, and `map`.

Core assembly paths:

```bash
# Iterative multi-k assembly
anchr asm multik reads.fq.gz -o unitigs.fa --all-masters

# Assemble reads directly with pooled multi-k OLC
anchr asm olc R1.fq.gz R2.fq.gz -o contigs.fa

# Merge pre-assembled unitig files with OLC
anchr asm olc k40.fa k80.fa -o merged.fa --unitigs

# Extend contig ends with read support
anchr asm extend unitigs.fa reads.fq.gz -o unitigs.ext.fa

# Select reliable anchors using read coverage
anchr asm anchor unitigs.fa reads.fq.gz -o anchors.fa

# Perfect-match reads back to an assembly
anchr asm map unitigs.fa R1.fq.gz R2.fq.gz \
    --outm mapped.sam --outu unmapped.sam
```

See [docs/asm.md](docs/asm.md) for the full command reference.

### Workflow generation

`anchr template` creates workflow scripts from QC and trimming through assembly
and evaluation:

```bash
anchr template \
    --genome 5000000 \
    --cov "40 80" \
    --unitigger multik \
    --parallel 16
```

## Runtime dependencies

The Rust build provides `anchr` and its core algorithms. Generated workflows
also use commands from `pgr` and selected external programs.

Required for the modern assembly workflow:

* `anchr`
* `pgr`
* `parallel`, `jq`, and `pigz`
* `quast` for final assembly evaluation

Optional tools include FastQC, SPAdes, MEGAHiT, BWA, samtools, GATK, and
mosdepth for comparison and variant-calling workflows.

```bash
anchr dep check | bash
anchr dep install | bash
```

The legacy BBTools, dazzler, bcalm, sickle, quorum, and Picard workflow calls
have been replaced by `fq`/`asm` commands or `pgr` base-layer commands. They
are not required for the modern assembly path.

## Quality checks

```bash
cargo test -- --test-threads=1
cargo fmt --all -- --check
cargo clippy -- -D warnings

# Layered assembly regression gates
bash scripts/asm-gate.sh smoke
bash scripts/asm-gate.sh single
bash scripts/asm-gate.sh full g37
```

`smoke` performs a byte-level golden comparison. `single` reports count, N50,
and peak RSS trends. `full` runs the complete G37, MG1655, or DH5alpha
workflow through QUAST; `# misassemblies = 0` is the hard acceptance criterion.

## Documentation

* [FASTQ commands](docs/fq.md)
* [Assembly commands](docs/asm.md)
* [SAM commands](docs/sam.md)
* [File formats](docs/formats.md)
* [Assembly gate baselines](scripts/asm_gate.md)
* [Project architecture and status](notes/project-understanding.md)
* [Current TODO list](notes/todo.md)
* [Benchmark reports](notes/benchmarks/README.md)
* [Model-organism datasets and results](results/model_org.md)

## Author

Qiang Wang <wang-q@outlook.com>

## License

MIT
