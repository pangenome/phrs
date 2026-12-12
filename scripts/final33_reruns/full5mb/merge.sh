#!/bin/bash
# Merge the K chunk calls of submit.sh into one calls.tsv and per_window.tsv, check that every one of the 18,794 flanks has
# exactly one call, and the regression: the calls and per-window rows of the 1,110 saturated flanks must equal the earlier exact
# call of those flanks (F001fixed.f773342.sat1110, reduced_call.sbatch on the same PAFs).
# usage: bash merge.sh OUTNAME K
set -euxo pipefail
S=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb; O=$S/$1; K=$2; M=$O/F001full.f773342.all18794
echo "[$(date -Is)] merge $K chunks of $O"
for t in calls per_window; do
  [ $(ls $O/calls/k*.$t.tsv | wc -l) -eq $K ] || { echo "ERROR $(ls $O/calls/k*.$t.tsv | wc -l) $t files, expected $K"; exit 1; }
  { head -1 $O/calls/k0.$t.tsv; for k in $(seq 0 $((K - 1))); do tail -n +2 $O/calls/k$k.$t.tsv; done; } > $M.$t.tsv
  for k in $(seq 1 $((K - 1))); do cmp <(head -1 $O/calls/k0.$t.tsv) <(head -1 $O/calls/k$k.$t.tsv); done
  echo "$t rows $(( $(wc -l < $M.$t.tsv) - 1 ))"
done
tail -n +2 $M.calls.tsv | cut -f1 | sort > $O/seqs.called; sort $S/sat5mb.queries.txt > $O/seqs.expected
echo "calls: distinct $(uniq $O/seqs.called | wc -l), duplicated $(uniq -d $O/seqs.called | wc -l), expected $(wc -l < $O/seqs.expected)"
cmp $O/seqs.called $O/seqs.expected
R=$S/F001fixed.f773342.sat1110
for t in calls per_window; do
  awk -F'\t' 'NR == FNR {k[$1]; next} FNR > 1 && $1 in k' $S/sat5mb.targets.txt $M.$t.tsv | sort > $O/reg.$t.full
  tail -n +2 $R.$t.tsv | sort > $O/reg.$t.sat1110
  echo "regression $t: full $(wc -l < $O/reg.$t.full) rows, sat1110 $(wc -l < $O/reg.$t.sat1110) rows, identical: $(cmp -s $O/reg.$t.full $O/reg.$t.sat1110 && echo yes || echo NO)"
done
echo "[$(date -Is)] done: $M.{calls,per_window}.tsv"
