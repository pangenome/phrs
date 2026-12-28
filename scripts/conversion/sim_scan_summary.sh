#!/bin/bash
# Summary of the conversion scan on the ends simulated without exchange (sim_scan_array.sbatch) and on the real final scan, for the audit:
# per replicate the bins, scored bins, scored bins with a paralogous arm and converted bins (same counts for the real scan). Run on octopus01, writes to OUTDIR.
# usage: bash sim_scan_summary.sh OUTDIR
set -euxo pipefail
H=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/conv_threshold_check; D=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/certain/review/no11; O=$1; mkdir -p $O
cnt='$1 != "target" {n++; if ($7 == 1) {s++; if ($9 != "NA") {sp++; c += $13}}} END {printf "%d\t%d\t%d\t%d\n", n, s, sp, c}'
{ printf "set\tscenario\tallelic_divergence\tseed\tbins\tscored\tscored_with_paralog_arm\tconverted_with_paralog_arm\n"
  printf "real\tdata\tNA\tNA\t%s\n" "$(cat $H/scan/chunk_*.bins.tsv | awk -F'\t' "$cnt")"
  for d in $D/simarms/*.seed*; do b=$(basename $d); sc=${b%%.theta*}; t=${b#*.theta}; t=${t%.par*}; sd=${b##*.seed}
    printf "sim\t%s\t%s\t%s\t%s\n" $sc $t $sd "$(xz -dc $d/bins.tsv.xz | awk -F'\t' "$cnt")"; done; } > $O/sim_scan_summary.tsv
md5sum $H/conversion_scan.py $D/sim_duplication_null.py > $O/sim_scan_scripts.md5
wc -l $O/sim_scan_summary.tsv
