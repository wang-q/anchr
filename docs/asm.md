# anchr asm

`anchr asm` provides assembly-related tools: building contigs/unitigs from
reads and mapping reads back to an assembly.

## Subcommands

*   `contig`: Assemble reads into contigs (tadpole-compatible).
*   `unitig`: Assemble reads into maximal unitigs (BCALM-style compaction).
*   `anchor`: Select reliable anchors (properly covered regions) from
    unitigs by read coverage.
*   `map`: Map reads to a reference requiring perfect matches (bbmap
    perfectmode replacement).
*   `ovlp`: Find exact overlaps between unitigs (OLC stage 1).
*   `layout`: Chain unitigs into layouts from an overlap PAF (OLC stage 2).
*   `cns`: Stitch layouts into consensus contigs (OLC stage 3).
*   `extend`: Extend contig ends along read-supported k-mer paths.
*   `multik`: Assemble reads into long unitigs by iterating over increasing
    k (cross-round junction validation).
*   `olc`: Assemble reads into contigs via multi-k unitig OLC (full
    pipeline).

---

## contig

Assembles reads into contigs through the k-mer graph, reproducing the
BBTools `tadpole.sh` contig mode (the default mode when no `ecc`/`extend`
flag is set). K-mers are counted with a quality gate, contigs are seeded
from k-mers above a depth threshold and extended greedily in both
directions, stopping at branches and dead ends, then bubbles are resolved
and contigs are sorted longest-first. This replaces the tadpole assembly
steps of the anchr `2_insert_size` and `unitigs` flows. Bubble popping is
enabled by default (tadpole `popbubbles=t`); `--no-bubbles` keeps
parallel-path contigs separate (tadpole `popbubbles=f`), which preserves
both branches of a bubble instead of merging them into one representative
path. For the strict graph-compression counterpart (maximal unitigs, no
seeded extension), see [`anchr asm unitig`](#unitig).

```bash
anchr asm contig [OPTIONS] <infiles>...
```

### Options

*   `-k, --kmer <int>`: K-mer length (default 31; up to 256, the k-mer key
    table limit — k > 64 uses multi-word k-mers).
*   `-o, --outfile <file>`: Output FASTA filename (default: stdout).
*   `--min-contig-len <int>`: Minimum contig length (default:
    `max(124, 2*k)`).
*   `--min-count-seed <int>`: Minimum k-mer depth to seed a contig
    (tadpole `mincountseed`, default 3).
*   `--min-coverage <float>`: Minimum mean k-mer coverage for a contig
    (tadpole `mincoverage`, default 1.0).
*   `--no-bubbles`: Keep parallel-path contigs separate; disable bubble
    popping (default: bubble popping on, matching tadpole `popbubbles=t`).
*   `--list-files`: Treat `<infiles>` as list files, one sequence file path
    per line (paths may be relative to the current directory; blank lines
    and `#` comments are ignored).
*   `-p, --parallel <int|auto>`: Worker threads for k-mer counting
    (default: half of logical cores, capped at 8; `auto` = all cores);
    the walk stays deterministic single-pass.

Input is one or more FASTA/FASTQ files, plain or gzipped. Pairing is
irrelevant for assembly: every record from every file contributes its
k-mers in order, so unpaired reads and files with an odd number of records
work fine (BCALM semantics).

### Examples

1.  **Assemble contigs from corrected reads**:
    ```bash
    anchr asm contig pe.cor.fa -o unitigs_K31.fasta --kmer 31
    ```

2.  **Assemble from paired-end reads (legacy `2_insert_size` workflow)**:
    ```bash
    anchr asm contig R1.fq.gz R2.fq.gz -o contigs.fasta
    ```

3.  **Raise the minimum contig length**:
    ```bash
    anchr asm contig in.fq -o out.fasta --min-contig-len 500
    ```

4.  **Assemble from a list of files**:
    ```bash
    anchr asm contig files.list -o contigs.fasta --list-files
    ```

---

## unitig

Assembles reads into maximal unitigs through the k-mer graph, following the
BCALM 2 compaction semantics (GATB `ograph.cpp` `graph3`): every solid
k-mer (count >= 3) extends in both directions only while it has exactly one
solid successor whose own predecessor is also unique, so the assembly stops
at branches, junctions, coverage gaps, and loops. Parallel paths stay
separate (no bubble popping), and the result is independent of the k-mer
scan order.

This is the strict graph-compression counterpart of
[`anchr asm contig`](#contig), whose seeded contig mode keeps extending
through weak branches (tadpole-compatible). Unitigs are best suited to
high-coverage or error-corrected input, such as `pe.cor.fa` from the legacy
`anchr unitigs` workflow (now assembled with `asm unitig` or `asm multik`).

```bash
anchr asm unitig [OPTIONS] <infiles>...
```

### Options

*   `-k, --kmer <int>`: K-mer length (default 31; up to 256, the k-mer key
    table limit — k > 64 uses multi-word k-mers).
*   `-o, --outfile <file>`: Output FASTA filename (default: stdout).
*   `--min-contig-len <int>`: Minimum unitig length (default: 0 — keep all
    unitigs, matching bcalm's lossless compaction; pass a positive value to
    filter).
*   `--min-count-seed <int>`: Solid k-mer count threshold (default 3, like
    bcalm `-abundance-min`).
*   `--links`: Append BCALM-style `L:+:<to>:<sign>` links to unitig FASTA
    headers (links connect unitigs sharing an endpoint (k-1)-mer).
*   `--gfa`: Emit a GFA 1.0 graph (`H`/`S`/`L` lines, overlap `(k-1)M`)
    instead of FASTA; `S` rows carry `LN:i:`/`KC:i:`/`km:f:` tags like the
    bcalm `convertToGFA.py` output.
*   `--all-abundance-counts`: Append `ab:Z:<c1> <c2> ...` to FASTA headers,
    one canonical k-mer count per position (bcalm `-all-abundance-counts`).
*   `--dfa`: Use the DFA-state walk engine (cuttlefish-style classification
    + O(1) state lookups). **This is the default** since 2026-08-14
    (k=31 -18%, k=99 -23% wall vs the bucket-scan walk, byte-identical
    output); kept as an explicit flag for compatibility.
*   `--no-dfa`: Disable the DFA-state walk and use the bucket-scan walk.
*   `--supermer`: FastK-style super-mer two-stage counting (pgr
    `kmer::supermer`, adaptive minimizer `min(12, max(5, ceil(k/4)),
    k-1)`). **Default counter** for FASTA and FASTQ: pgr's quality-gated
    path carries the same `min_prob` sliding-window semantics as the direct
    counter, so FASTQ counts identically (byte-identical output). On raw
    unmerged reads the shorter runs can cost a little wall/RSS — use
    `--no-supermer` to force the direct streamed counter.
*   `--supermer-m <int>`: Minimizer length for `--supermer` (experimental
    sweep; m=8 is best on G37 k=31, m=12 on k=99).
*   `--list-files`: Treat `<infiles>` as list files, one sequence file path
    per line (blank lines and `#` comments are ignored).
*   `-p, --parallel <int|auto>`: Worker threads for the whole pipeline
    (k-mer counting + `--dfa` classification when enabled; default: half of
    logical cores, capped at 8; `auto` = all cores). The walk stays
    deterministic single-threaded.

Input is one or more FASTA/FASTQ files, plain or gzipped. Pairing is
irrelevant for assembly (BCALM semantics): unpaired reads and files with an
odd number of records work fine.

### Examples

1.  **Assemble unitigs from corrected reads**:
    ```bash
    anchr asm unitig pe.cor.fa -o unitigs_K31.fasta --kmer 31
    ```

2.  **Assemble from paired-end reads**:
    ```bash
    anchr asm unitig R1.fq.gz R2.fq.gz -o unitigs.fasta
    ```

3.  **Raise the minimum unitig length**:
    ```bash
    anchr asm unitig in.fq -o out.fasta --min-contig-len 500
    ```

4.  **Raise the solid k-mer threshold (bcalm `-abundance-min` equivalent)**:
    ```bash
    anchr asm unitig in.fq -o out.fasta --min-count-seed 5
    ```

5.  **Emit the unitig graph as GFA**:
    ```bash
    anchr asm unitig in.fq -o unitigs.gfa --gfa
    ```

6.  **Assemble from a list of files with per-k-mer abundances**:
    ```bash
    anchr asm unitig files.list -o unitigs.fa --list-files \
        --all-abundance-counts
    ```

---

## anchor

Selects the reliable anchors of the unitigs by mapping the reads back with
perfect matches (`anchr asm map` semantics), computing the per-base depth,
and keeping positions inside `[lower, upper]`:
`lower = max(mincov, (median - mscale*MAD)/lscale)`,
`upper = (median + mscale*MAD)*uscale`.
Low-coverage positions are likely errors, high-coverage positions likely
repeats; both are excluded, and the remaining contiguous stretches are the
anchors (legacy `anchr anchors` flow, modern `asm` implementation).

Anchors are the reliable fragments to feed the OLC merge: assemble per
coverage set with `anchr asm multik`, select anchors per set, then merge
them all with `anchr asm olc --unitigs`.

```bash
anchr asm anchor [OPTIONS] <unitig.fa> <reads...>
```

### Options

*   `-o, --outfile <file>`: Output FASTA filename (default: stdout).
*   `--mincov <int>`: Absolute floor for the lower coverage bound (default 5).
*   `--mscale <float>`: Median absolute deviation multiplier (default 3).
*   `--lscale <float>`: Lower-window divider (default 3).
*   `--uscale <float>`: Upper-window multiplier (default 2).
*   `--min-anchor-len <int>`: Minimum anchor length in bases (default 500).
*   `-k, --kmer <int>`: Seed k-mer length for the perfect-match read mapping
    (default 31).
*   `-p, --parallel <int>`: Worker threads for the read mapping (1..=1024,
    default 8).
*   `--stats <file>`: Output TSV with
    Mapped/median/MAD/lower/upper/SumOthers.
*   `--list-files`: Treat `<infiles>` as list files, one sequence file path
    per line (blank lines and `#` comments are ignored).

The first input is the unitig/contig FASTA; the remaining inputs are the read
files (FASTA/FASTQ, plain or gzipped) — use the SAME coverage subset that
produced the unitigs (not the full read set), so the depth matches. Output
FASTA names carry the source unitig and interval
(`anchor_<n>_<unitig>_<start>-<end>`), 70-column wrapped.

### Examples

1.  **Anchors from one coverage set**:
    ```bash
    anchr asm anchor k40.fa reads40.fq.gz -o anchors40.fa
    ```

2.  **Tune the coverage window**:
    ```bash
    anchr asm anchor k40.fa reads40.fq.gz -o anchors40.fa \
        --mincov 10 --mscale 3 --lscale 3 --uscale 2 --min-anchor-len 1000
    ```

---

## map

Maps reads to a reference (typically an assembly) requiring every read to
match exactly: no mismatches and no gaps, mirroring BBTools
`bbwrap.sh perfectmode maxindel=0 strictmaxindel`. This replaces the bbwrap
call of the anchr `anchors` flow, whose downstream only needs the
mapped/unmapped counts and the per-base coverage.

Mapping is seed-and-verify: the reference's canonical k-mers are indexed
once (sorted, radix), each read seeds on its first k-mer, and every
candidate position is verified over the full read length (forward or
reverse strand). Reads matching multiple positions are reported at all of
them (`ambiguous=all` semantics).

Per-base coverage is not accumulated in memory here: it is derived from the
mapped SAM with `pgr sam to-rg` and `pgr rg coverage` (see examples), which
is cheaper when the reference is large and keeps the mapping command
single-purpose.

With `--paired`, the two read files are interleaved as R1/R2 pairs: a pair
is mapped only when both ends match perfectly, and the SAM carries pair
flags (0x1/0x2/0x40/0x80), mate coordinates and signed TLEN. This supports
insert-size estimation with `pgr sam ihist` (anchr `2_insert_size` step).

```bash
anchr asm map [OPTIONS] <ref.fa> <reads.fq...>
```

### Options

*   `-k, --kmer <int>`: Seed k-mer length (default 31, range 1..=256).
*   `--outm <file>`: SAM output of perfectly matched reads.
*   `--outu <file>`: SAM output of unmapped reads.
*   `--paired`: Map reads as R1/R2 pairs (exactly 2 read files; pairs with
    an unmapped end go to `--outu`).
*   `--max-reads <int>`: Stop after processing this many read records
    (pairs count as two).
*   `-p, --parallel <int>`: Worker threads for the rayon mapping pool
    (1..=1024, default 8); output stays deterministic and in input order.

### Examples

1.  **Map reads back to an assembly (legacy anchors workflow)**:
    ```bash
    anchr asm map UT.fasta R1.fq.gz R2.fq.gz \
        --outm mapped.sam --outu unmapped.sam
    ```

2.  **Derive per-base coverage from the mapped SAM (legacy anchors workflow)**:
    ```bash
    pgr sam to-rg mapped.sam | pgr rg coverage stdin -m 2 -o cov.json
    ```

3.  **Map paired reads and estimate the insert size (legacy
    `2_insert_size` workflow)**:
    ```bash
    anchr asm map UT.fasta R1.fq.gz R2.fq.gz --paired \
        --outm mapped.sam --outu unmapped.sam --max-reads 1000000
    pgr sam ihist mapped.sam -o insert_size.ihist.txt
    ```

4.  **Use a longer seed k-mer**:
    ```bash
    anchr asm map ref.fa reads.fq.gz -k 41 --outm mapped.sam
    ```

---

## ovlp

Finds exact overlaps between unitigs by seeding a canonical k-mer index
with the boundary k-mers of every unitig and verifying each candidate by
extension, so overlaps are exact and error-free (unitigs come from the de
Bruijn graph). This is the overlap stage of the OLC assembly pipeline; the
caller is expected to assemble unitigs at several k values first and pass
the FASTA files here.

Overlaps are written as PAF with an `ov:A:D` (dovetail) or `ov:A:C`
(contain) tag. Unitig names are prefixed with the input file stem
(`stem:name`) so identical `unitig_<id>` names across k files stay unique.

```bash
anchr asm ovlp [OPTIONS] <infiles>...
```

### Options

*   `-o, --outfile <file>`: Output PAF filename (default: stdout).
*   `--overlap-k <int>`: Seed k-mer length (default 17; 1..=256, clamped to
    the shortest unitig).
*   `--min-overlap <int>`: Minimum accepted overlap length in bases
    (default 34).

### Examples

1.  **Overlap unitigs from two k values**:
    ```bash
    anchr asm ovlp k21.fa k51.fa -o ovlp.paf
    ```

2.  **Raise the seed and minimum overlap**:
    ```bash
    anchr asm ovlp unitigs.fa -o ovlp.paf --overlap-k 21 --min-overlap 51
    ```

---

## layout

Builds greedy layouts from the exact overlaps produced by `anchr asm ovlp`:
every unitig end gets its best extension edge, unplaced unitigs are seeded
longest-first, and chains grow in both directions through mutual-best
junctions. Ambiguous junctions (two near-equal best partners, e.g. repeats)
and non-reciprocal edges stop the chain, so branches stay separate and no
heuristic picks a bubble path.

The unitig FASTA files must be the same files passed to `anchr asm ovlp` (the
`stem:name` prefixes are re-derived here and must match the PAF names). The
PAF file is the first positional argument.

Output is a layout TSV (no header), one line per step:
`contig_id<TAB>step<TAB>unitig_name<TAB>strand<TAB>q_start<TAB>q_end<TAB>overlap_len`
where `q_start`/`q_end` is the unitig's interval in the contig and
`overlap_len` is the exact overlap with the previous step (0 for the first
step).

```bash
anchr asm layout <paf> <infiles>... -o layout.tsv
```

### Options

*   `-o, --outfile <file>`: Output layout TSV filename (default: stdout).
*   `--filter-contained`: Drop unitigs fully contained in a longer unitig
    before layout (the same redundancy reduction the `asm olc` driver runs
    internally).

### Examples

1.  **Layout overlaps from two k values**:
    ```bash
    anchr asm layout ovlp.paf k21.fa k51.fa -o layout.tsv
    ```

---

## cns

Stitches the layouts produced by `anchr asm layout` into consensus contigs.
Overlaps are exact, so each layout is walked in order, every unitig is
oriented by its strand, and only the bases beyond the exact overlap with
the previous step are appended. A layout whose overlapping bases disagree
with the already-stitched contig is reported as an error (exact overlaps
must agree).

The unitig FASTA files must be the same files passed to `anchr asm ovlp` and
`anchr asm layout`. The layout TSV is the first positional argument.

Output is FASTA (`>contig_<id> len=...,cov=...`, 70-column wrap, longest
first); `cov` is the approximate unitig depth (sum of unitig lengths over
the contig length).

```bash
anchr asm cns <layout.tsv> <infiles>... -o contigs.fa
```

### Options

*   `-o, --outfile <file>`: Output FASTA filename (default: stdout).
*   `--min-contig-len <int>`: Minimum contig length (default 500).
*   `--dedup-ratio <float>`: Drop a contig when a longer kept contig covers
    this fraction of it `(0.0, 1.0]`; 1.0 = exact substring, <1.0 merges
    boundary-differing near-duplicates (default 1.0).

### Examples

1.  **Consensus from a layout**:
    ```bash
    anchr asm cns layout.tsv k21.fa k51.fa -o contigs.fa
    ```

2.  **Drop short contigs**:
    ```bash
    anchr asm cns layout.tsv unitigs.fa -o contigs.fa --min-contig-len 500
    ```

---

## extend

Walks each contig end base-by-base through the reads' k-mer graph: a base is
appended only when it has a strict majority of read support (>= `--min-support`
reads and >= 2x the runner-up), so junctions and repetitive contexts stop the
extension instead of joining distant loci. This closes small coverage gaps at
contig ends (megahit local-assembly goal) without reassembling the reads; the
output keeps the input contig order and leaves unsupported ends unchanged.

```bash
anchr asm extend [OPTIONS] <contigs.fa> <reads...>
```

### Options

*   `-k, --kmer <int>`: Seed k-mer length (default 31; 2..=256, the k-mer key
    limit).
*   `-o, --outfile <file>`: Output FASTA filename (default: stdout).
*   `--max-extend <int>`: Maximum extension in bases per contig end (default
    500).
*   `--min-support <int>`: Minimum read support for each appended base
    (default 2).
*   `--min-extend <int>`: Minimum total extension to keep (default 0).
*   `--min-len <int>`: Minimum input contig length to extend (shorter contigs
    pass through unchanged; default 1000).

The extension is capped at `--max-extend` bases per end and discarded when
both ends together extend less than `--min-extend` bases. Output sequences
are wrapped at 70 columns.

### Examples

1.  **Extend unitigs with the reads they were assembled from**:
    ```bash
    anchr asm extend unitigs.fasta pe.cor.fa.gz -o unitigs.ext.fasta
    ```

2.  **Raise the read-support bar**:
    ```bash
    anchr asm extend unitigs.fasta reads.fq.gz --min-support 3 -o out.fasta
    ```

---

## multik

Iterates the unitig graph over increasing k-mer lengths (metaMDBG-style
cross-round validation): pass 0 assembles maximal unitigs at the first k,
then every later k validates the previous graph. Each unitig link's bridge
k-mer — the current-k window covering the shared `(k_prev-1)`-mer junction —
must be solid (count >= `--min-count-extend`) in the reads plus the previous
unitigs, and every internal k-mer of a long-enough unitig must stay solid
(chimeric-unitig cleanup). Links must also have reads fully covering a
junction-spanning probe (bridging-read validation, metaMDBG RepeatRemover
semantics), and unitigs are split at internal windows no read supports —
chimeric joins (relocations) are pruned before compaction. A progressive
abundance filter prunes low-abundance branching/isolated unitigs (main-path
chains are always kept) and carries the pruned branches into the next round
(megahit bubble re-feeding), so strain/polymorphic sequences keep
participating in assembly. Megahit-style tip and weak-link cleaning runs on
the final compacted unitigs. See `notes/design/asm-multik.md`.

This is the iterative counterpart of `anchr asm olc` (parallel multi-k
pooling + heuristic layout): junctions are accepted only when the larger k's
k-mer count supports them, which selects bubble branches without heuristics
and avoids the multi-k redundancy of pooled OLC.

By default the smallest k is the master k (its pass-0 skeleton is validated
by every larger k). With `--all-masters` every k is a master in one
invocation, k-major order: the count table at each k is built once and
shared by every master's pass 0 and validation rounds, and all masters'
unitigs are merged into the output — replacing the template's one
invocation per master (which re-counted the reads once per master and
round). Each per-k table is dropped after its iteration, so peak memory
stays at ~two tables regardless of the ladder length. With
`--all-masters --use-guide` the first master's validated unitigs guide the
later masters (megahit `seq2sdbg --contig` semantics).

Input is one or more FASTA/FASTQ files, plain or gzipped; pairing is
irrelevant for assembly (BCALM semantics), and `--list-files` accepts a
one-path-per-line list.

```bash
anchr asm multik [OPTIONS] <infiles>...
```

### Options

*   `-k, --kmer <int,int,...|auto>`: Comma-separated increasing k-mer
    lengths, or `auto` (default): the fixed ladder
    `31,41,51,61,71,81,101,121,128,160,192` truncated at
    `clamp(N50/2, 81, 192)`. The top stays at 192 because higher master ks
    fragment on residual read errors; tune per dataset with explicit ks
    (sorted and deduplicated internally).
*   `-o, --outfile <file>`: Output FASTA filename (default: stdout).
*   `--min-count-seed <int>`: Solid k-mer count threshold for pass 0
    (default 3).
*   `--min-count-extend <int>`: Solid k-mer count threshold for
    cross-round validation (default 2).
*   `--merge-similar <float>`: Bubble merge: minimum sequence similarity of
    the collapsed alternative paths (default 0.95; in `(0.0, 1.0]`).
*   `--merge-len <int>`: Bubble merge: maximum alternative-path length as a
    multiple of the master k (default 20; 1..=1024).
*   `-p, --parallel <int>`: Worker threads for counting (default 0 = all
    cores).
*   `--all-masters`: Every k in `--kmer` is a master validated by the
    larger ks; one invocation shares the reads count per k across masters
    (k-major order) and merges all masters' unitigs into the output.
*   `--use-guide`: With `--all-masters`: the first master's validated
    unitigs guide the later masters (each contig feeds their counts as
    pseudo-reads repeated to the solid threshold).
*   `--guide-contigs <file>`: Extra contig FASTA counted as pseudo-reads
    (each record repeated to `--min-count-seed`) alongside the reads, the
    file-based counterpart of `--use-guide` for single-master invocations.
*   `--print-ks`: Print the k-mer lengths derived from the read-length N50
    (same list `--kmer auto` uses) and exit.
*   `--list-files`: Treat `<infiles>` as list files, one sequence file path
    per line (blank lines and `#` comments are ignored).

### Examples

1.  **Iterate over three k values**:
    ```bash
    anchr asm multik reads.fq.gz -o unitigs.fa
    ```

2.  **Use explicit k values**:
    ```bash
    anchr asm multik reads.fq.gz -o unitigs.fa --kmer 21,51,81
    ```

3.  **Multi-master single invocation with guide**:
    ```bash
    anchr asm multik reads.fa -o unitigs.fa --all-masters --use-guide
    ```

4.  **Raise the validation threshold**:
    ```bash
    anchr asm multik reads.fa -o unitigs.fa --min-count-extend 3
    ```

---

## olc

Runs the full OLC pipeline in memory: for every k in `--kmer` the reads are
assembled into maximal unitigs (`anchr asm unitig` semantics), all unitigs are
pooled as pseudo-reads, exact overlaps are found (`anchr asm ovlp`), layouts
are built greedily (`anchr asm layout`), and each layout is stitched into a
consensus contig (`anchr asm cns`). With `--unitigs`, already-assembled
unitig/contig files are used directly and the per-k assembly stage is skipped.
See `notes/design/asm-olc.md`.

Unitigs are named `k<k>:unitig_<id>` so the per-k sets stay distinguishable
and reproducible. Overlaps are exact (error-free unitigs), layouts stop at
ambiguous junctions and non-reciprocal edges, and no bubble heuristics are
applied.

Input is one or more FASTA/FASTQ files, plain or gzipped; pairing is
irrelevant for assembly (BCALM semantics), and `--list-files` accepts a
one-path-per-line list.

```bash
anchr asm olc [OPTIONS] <infiles>...
```

### Options

*   `-k, --kmer <int,int,...>`: Comma-separated k-mer lengths for the unitig
    sets (default `21,51,81`; each k in 1..=256).
*   `-o, --outfile <file>`: Output FASTA filename (default: stdout).
*   `--min-count-seed <int>`: Solid k-mer count threshold for unitig
    assembly (default 3).
*   `--overlap-k <int>`: Seed k-mer length for overlap detection (default
    17; 1..=256).
*   `--min-overlap <int>`: Minimum accepted overlap length in bases (default
    34).
*   `--min-contig-len <int>`: Minimum output contig length (default 500).
*   `--unitigs`: Treat inputs as already-assembled unitigs/contigs, one FASTA
    file per sample or coverage set. Skips S0 unitig assembly; `--kmer` and
    `--min-count-seed` are ignored in this mode. Do not concatenate separate
    sets into one file because the source file name is used as the group tag.
*   `--keep-dir <dir>`: Write the intermediate unitigs/ovlp/layout files
    for debugging and inspection (the names there omit the `stem:` prefix
    the standalone ovlp/layout/cns commands derive, so the files are not
    directly re-runnable through those commands as-is).
*   `--list-files`: Treat `<infiles>` as list files, one sequence file path
    per line (blank lines and `#` comments are ignored).
*   `--cross-validate`: With `--unitigs` over multiple files (one sample
    per file): drop contigs whose two ends are each covered by at least 2
    other files' contigs while no other file's contig spans the middle
    junction — single-sample chimeric joins whose sequence the other
    files carry separated (requires `--unitigs`).

### Examples

1.  **Assemble a small metagenome with three k values**:
    ```bash
    anchr asm olc reads.fq.gz -o contigs.fa --kmer 21,51,81
    ```

2.  **Keep the intermediates and raise the minimum contig length**:
    ```bash
    anchr asm olc R1.fq.gz R2.fq.gz -o contigs.fa \
        --kmer 21,51,81 --min-contig-len 1000 --keep-dir stage/
    ```

3.  **Assemble from a list of files**:
    ```bash
    anchr asm olc files.list -o contigs.fa --kmer 21,51,81 --list-files
    ```

4.  **Merge pre-assembled unitig sets without reassembling reads**:
    ```bash
    anchr asm olc k40.fa k80.fa -o contigs.fa --unitigs
    ```
