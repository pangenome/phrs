#!/bin/bash
# Run bw_from_matrices.py on the final-set contact runs (cascade/stats, cascade_flank) with the current and the freq754 partitions.
set -euxo pipefail
F33=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33; W=$F33/freq754; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
OUT=$W/bw_freq754.tsv; [ -e $OUT ] && { echo "ERROR $OUT exists"; exit 1; }
$PY $(dirname $0)/bw_from_matrices.py /moosefs/guarracino/HPRCv2/scripts/community/analyze_hic_communities.py \
  /moosefs/guarracino/HPRCv2/PHR_III/similarity/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv $W/arm.communities.freq754.paper_names.tsv $OUT \
  $F33/cascade/stats/* $(ls -d $F33/cascade_flank/* | grep -v regression_)
