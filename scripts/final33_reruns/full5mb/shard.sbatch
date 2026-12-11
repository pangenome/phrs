#!/bin/bash
#SBATCH -c 4 --mem 8G -t 1-00:00:00
# Step 1 of submit.sh: task t reads every NT-th PAF of pafs.txt and writes each record whose query chunk differs from its
# target chunk (chunks.tsv) to revshard/k<query chunk>/t<t>.paf.gz; counts per chunk are written in the same pass to counts/t<t>.tsv.
# usage: sbatch -a 1-NT shard.sbatch OUT NT K
set -euxo pipefail
O=$1; NT=$2; K=$3; t=$SLURM_ARRAY_TASK_ID
BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
echo "[$(date -Is)] start task $t of $NT on $(hostname), K $K"
awk -v t=$t -v NT=$NT '(NR - 1) % NT == t - 1' $O/pafs.txt > $O/counts/t$t.files
echo "files $(wc -l < $O/counts/t$t.files)"
rm -f $O/revshard/k*/t$t.paf.gz $O/counts/t$t.tsv.part
while read f; do zcat $f; done < $O/counts/t$t.files | awk -F'\t' -v O=$O -v t=$t -v B=$BGZ -v K=$K '
  NR == FNR {c[$1] = $2; next}
  { if (!($1 in c) || !($6 in c)) {print "ERROR name not in chunks.tsv: " $1 " " $6 > "/dev/stderr"; bad = 1; exit 1}
    n++; q = c[$1]; if (q == c[$6]) {same++; next}
    print | (B " > " O "/revshard/k" q "/t" t ".paf.gz"); m[q]++ }
  END { if (bad) exit 1; for (k = 0; k < K; k++) {close(B " > " O "/revshard/k" k "/t" t ".paf.gz"); print k "\t" m[k] + 0 > O "/counts/t" t ".tsv.part"}
        print "records " n + 0 ", same chunk (not sharded) " same + 0 ", sharded " n - same > "/dev/stderr" }' $O/chunks.tsv -
mv $O/counts/t$t.tsv.part $O/counts/t$t.tsv
cat $O/counts/t$t.tsv | tr '\n' ' '; echo
echo "[$(date -Is)] done task $t"
