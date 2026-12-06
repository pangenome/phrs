#!/bin/bash
# Mantel with all bins on the arms that keep unique bins (t0.05), to separate the effect of the arm subset from the bin restriction.
set -euxo pipefail
SD=$1; O=$2; T=0.05; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
CALLS=${PHR_TSV:-$SD/all-vs-all.1Mb.p95.id95.len.tsv}; DIST=${ARM_DIST:-$SD/hprcv2.1Mb.subtelo.arm_dist_matrix.tsv}  # PHR calls and arm distances: the environment of the run (contact_stats.sbatch names), else the copies in SD
C=""
for nm in CHM13_HiC:chm13 HG002_HiC:hg002 HG002_PoreC:hg002 HG002_CiFi:hg002; do n=${nm%%:*}; g=${nm##*:}
  $PY $SD/subset_arm_matrix.py $O/$g.t$T.$n.all.tsv $O/$g.t$T.$n.regions.tsv $O/$g.t$T.$n.allsame.tsv
  C="$C $n=$O/$g.t$T.$n.allsame.tsv"
done
$PY $SD/contact_controls_r3m3.py --dist $DIST --contact $C --cytobands $SD/chm13v2.0_cytobands_allchrs.bed \
  --calls $CALLS --perm 10000 --inter --out $O/mantel.t$T.allsame.tsv > $O/mantel.t$T.allsame.txt 2>&1
grep -P '\tmantel\tall\t' $O/mantel.t$T.allsame.tsv
