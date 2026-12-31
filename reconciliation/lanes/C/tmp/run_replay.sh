#!/bin/bash
set -euo pipefail
cd /home/erikg/phrs/reconciliation/lanes/C
X=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33
run() {
  G=$1; SD=$2
  g=${G,,}; RL=250; [ $G = HG002 ] || RL=150
  SEL_NAMES=tmp/sel_${G}_${SD}.txt python3 scripts/r2_sim_select.py simulate \
    $X/${g}_null.domains.tsv $X/${g}_null.ext.fa.gz tmp/selected_${G}_${SD} \
    --pairs-per-kb 60 --read-len $RL --profile $X/profiles/${g}_hic_whole.tsv.gz \
    --seed $SD --depth tmp/depth_${G}.tsv --dist $X/realdist/dist_${G}.inner.tsv \
    > tmp/replay_${G}_${SD}.log 2>&1
}
for G in CHM13 HG002; do for SD in 301 302 303; do run $G $SD & done; done
wait
