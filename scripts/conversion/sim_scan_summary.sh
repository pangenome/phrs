#!/bin/bash
# Summary of the conversion scan on the no-exchange simulations (sim_scan_array.sbatch) and on the real final scan, for the audit:
# per replicate the bins, scored bins, scored bins with a paralogous arm and converted bins (same counts for the real scan), and the
# sampled divergences logged by sim_duplication_null.py. Run on octopus01; writes to OUT (default data/audit_sources/homogenization on the cluster copy).
# usage: bash sim_scan_summary.sh OUTDIR
set -euxo pipefail
R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; H=$R/conv_threshold_check; O=$1; mkdir -p $O
cnt='$1 != "target" {n++; if ($7 == 1) {s++; if ($9 != "NA") {sp++; c += $13}}} END {printf "%d\t%d\t%d\t%d\n", n, s, sp, c}'
{ printf "set\tscenario\tparalog_target\tseed\tbins\tscored\tscored_with_paralog_arm\tconverted_with_paralog_arm\n"
  printf "real\tdata\tNA\tNA\t%s\n" "$(cat $H/scan/chunk_*.bins.tsv | awk -F'\t' "$cnt")"
  for d in $H/sim_scan/*.seed*; do b=$(basename $d); sc=${b%%.par*}; p=${b#*.par}; p=${p%.seed*}; sd=${b##*.seed}
    printf "sim\t%s\t%s\t%s\t%s\n" $sc $p $sd "$(xz -dc $d/bins.tsv.xz | awk -F'\t' "$cnt")"; done; } > $O/sim_scan_summary.tsv
{ printf "scenario\tparalog_target\tseed\tpair\tallelic_pct\tparalogous_pct\n"
  for d in $H/sim_scan/*.seed*; do b=$(basename $d); sc=${b%%.par*}; p=${b#*.par}; p=${p%.seed*}; sd=${b##*.seed}
    sed -nE "s/.*pair ([^:]+): sampled allelic divergence ([0-9.]+)%, paralogous ([0-9.]+)%.*/$sc\t$p\t$sd\t\1\t\2\t\3/p" $d/sim.log; done; } > $O/sim_scan_divergence.tsv
md5sum $H/conversion_scan.py $R/scripts/sim_duplication_null.py > $O/sim_scan_scripts.md5
wc -l $O/sim_scan_summary.tsv $O/sim_scan_divergence.tsv
