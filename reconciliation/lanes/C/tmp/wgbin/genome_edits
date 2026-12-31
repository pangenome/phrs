#!/bin/bash
# Same arguments, input and lines of output (in another order) as genome_edits (READS_TSV THREADS, genome on standard input): genome_seeds for the reads of at most 4096 bases whose pieces have at least 8, the exhaustive program for the others.
# Next to this script: genome_seeds and genome_edits under the name genome_edits.exhaustive
set -euo pipefail
D=$(cd "$(dirname "$0")"; pwd); W=$(mktemp -d "$1.fast.XXXX"); trap 'rm -r $W' EXIT; mkfifo $W/fa
awk -v a=$W/seeded.tsv -v b=$W/unseeded.tsv 'BEGIN {printf "" > a; printf "" > b} {print > (int(length($2) / ($3 + 1)) < 8 || length($2) > 4096 ? b : a)}' $1; wc -l $W/seeded.tsv $W/unseeded.tsv >&2
$D/genome_edits.exhaustive $W/unseeded.tsv $2 < $W/fa > $W/b.tsv & tee $W/fa | $D/genome_seeds $W/seeded.tsv $2 8 $W/none.tsv; wait $!; [ ! -s $W/none.tsv ]; cat $W/b.tsv
