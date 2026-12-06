#!/bin/bash
# Regression of the two-pass spike alignment (spike_wfmash.sbatch) with unchanged flanks (make_spike_fasta.py --mode none) against
# the final PAFs (pafset_allF001, all 18,827 flanks as queries): for each target, the sorted records whose query is in KEEP must be
# identical, apart from the ch:Z: tag (wfmash's internal chain counter, which depends on the run). Prints records in each set and the difference.
# usage: spike_regression.sh SPIKE_PAF_DIR TARGETS_TXT
set -euo pipefail
D=$1; TG=$2; P=/moosefs/guarracino/HPRCv2/PHR_III; F=$P/flank5mb/xpF/pafset_allF001; K=$P/pggb_final33/keep18794.txt
while read -r s; do
  b=$(echo "$s" | tr ':@#-' '____')
  zcat $F/hprcv2.1Mb.telo_500kb_trimmed.all-vs-$b.paf.gz | awk -F'\t' 'NR == FNR {k[$1]; next} $1 in k' $K - | sed -E 's/\tch:Z:[^\t]*//' | sort > /tmp/guarracino.reg.final
  zcat $D/$b.paf.gz | sed -E 's/\tch:Z:[^\t]*//' | sort > /tmp/guarracino.reg.spike
  echo "$s final $(wc -l < /tmp/guarracino.reg.final) spike $(wc -l < /tmp/guarracino.reg.spike) only_final $(comm -23 /tmp/guarracino.reg.final /tmp/guarracino.reg.spike | wc -l) only_spike $(comm -13 /tmp/guarracino.reg.final /tmp/guarracino.reg.spike | wc -l)"
done < $TG
