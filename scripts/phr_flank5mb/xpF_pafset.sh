#!/bin/bash
# PAF set for the -F 0.01 test: the paper's 18,827 target PAFs, with the 419 X/Y p targets replaced by the -F 0.01 rerun (symlinks)
set -euo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; D=$P/flank5mb/xpF; O=$D/pafset_F001; mkdir -p $O
n=0; r=0
for f in $P/all-vs-all.1Mb.p95/*.paf.gz; do
  b=$(basename $f); t=${b#hprcv2.1Mb.telo_500kb_trimmed.all-vs-}
  if [ -e $D/paf_F001/$t ] || grep -qxF "$(basename $t .paf.gz)" $D/targets_xyp.tr.txt; then ln -sfn $D/paf_F001/$t $O/$b; r=$((r + 1)); else ln -sfn $f $O/$b; fi
  n=$((n + 1))
done
echo "linked $n PAFs, $r replaced by the -F 0.01 rerun"
