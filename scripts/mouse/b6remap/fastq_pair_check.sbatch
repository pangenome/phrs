#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 6
#SBATCH --mem=8G
#SBATCH -t 24:00:00
#SBATCH -x octopus02,octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# Whole-run check of a paired FASTQ: N records in each mate, mates in the same order (every read name compared), and every read number 1..N
# present once (count, and sum and sum of squares modulo a prime against their expected values). usage: sbatch -J fq_SAMPLE fastq_pair_check.sbatch SRR N FQ1 FQ2
set -euxo pipefail
SRR=$1; N=$2; date; hostname
names () { zcat "$1" | awk 'NR % 4 == 1 {print $1} END {if (NR % 4) exit 3}'; }
paste -d' ' <(names $3 || echo READ_ERROR) <(names $4 || echo READ_ERROR) | awk -v s="@$SRR." -v N=$N 'BEGIN {p = 94906249; l = length(s) + 1}
  $1 != $2 || substr($1, 1, l - 1) != s {bad++; if (bad < 4) print "BAD", NR, $0; next}
  {i = substr($1, l) + 0; if (i < 1 || i > N) out++; m = i % p; a = (a + m) % p; b = (b + m * m) % p; if (i == NR) same++}
  END {for (i = 0; i < p; i++) {k = int((N - i) / p) + (i > 0 && N >= i ? 1 : 0); if (i == 0) k = int(N / p); ea = (ea + (k * i) % p) % p; eb = (eb + (k * ((i * i) % p)) % p) % p}
    printf "records %d expected %d, mates differ %d, out of range %d, sum %d expected %d, sum of squares %d expected %d, at their numbered position %d\n", NR, N, bad, out, a, ea, b, eb, same
    exit !(NR == N && !bad && !out && a == ea && b == eb)}'
date; echo "PASS $SRR"
