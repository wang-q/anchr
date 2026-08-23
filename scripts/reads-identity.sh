#!/usr/bin/env bash
# reads-identity.sh — reads-vs-target identity and error rate (QUAST 口径补列)
#
# Maps reads to a FASTA target (assembly consensus or reference) with
# bwa mem and reports, from the SAM NM/CIGAR fields of primary alignments:
#
#   mapped_reads  aligned_bp  errors  identity%  errors/100kbp
#
# errors = NM (edit distance: mismatches + indel bases); aligned_bp = sum
# of reference-aligned CIGAR columns (M,=,X,D); identity% = 100 * (1 -
# errors / aligned_bp). Same 100 kbp scale as QUAST's mm+indel columns,
# but against the TARGET sequence: mapping reads to the CONSENSUS separates
# real strain/read differences (reads vs reference) from consensus errors
# (g37-megahit-spades.md §7.1 / §8 P2 指标口径). Run twice (target =
# consensus, target = reference) to compare.
#
# Usage:
#   bash scripts/reads-identity.sh TARGET.fa READS... [-t THREADS]
#
# Example (G37 MR chain):
#   bash scripts/reads-identity.sh anchor.merge.fasta pe.cor.fa.gz

set -euo pipefail

TARGET="$1"; shift
THREADS=8
if [ "${1:-}" = "-t" ]; then
    THREADS="$2"; shift 2
fi
READS=("$@")

work="$(mktemp -d /tmp/reads-identity.XXXXXX)"
trap 'rm -rf "$work"' EXIT

cp "$TARGET" "$work/target.fa"
( cd "$work" && bwa index target.fa >/dev/null 2>&1 )
bwa mem -t "$THREADS" "$work/target.fa" "${READS[@]}" 2>/dev/null |
    awk '
        /^@/ { next }
        int($2 / 256) % 2 == 1 { next } # skip secondary alignments (0x100)
        {
            nm = 0
            if (match($0, /NM:i:[0-9]+/)) {
                split(substr($0, RSTART, RLENGTH), a, ":")
                nm = a[3]
            }
            aligned = 0
            num = ""
            cigar = $6
            for (i = 1; i <= length(cigar); i++) {
                ch = substr(cigar, i, 1)
                if (ch ~ /[0-9]/) {
                    num = num ch
                } else {
                    if (ch ~ /[M=XDN]/) aligned += num
                    num = ""
                }
            }
            if (aligned == 0) next
            reads++
            bp += aligned
            err += nm
        }
        END {
            if (bp == 0) exit 1
            printf "%d\t%d\t%d\t%.4f\t%.1f\n", reads, bp, err, \
                100 * (1 - err / bp), err / bp * 100000
        }
    '
