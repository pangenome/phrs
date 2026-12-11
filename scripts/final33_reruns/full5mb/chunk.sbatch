#!/bin/bash
#SBATCH -c 24 --mem 180G -t 2-00:00:00
# Step 2 of submit.sh: PHR call of chunk k = SLURM_ARRAY_TASK_ID. Inputs: the PAFs of the chunk's targets (names with :@#- as _
# in paf_F001_fixed, or in paf_rev_F001_fixed + paf_oth_F001) and revshard/k<k>, whose records are counted while copied to node
# /scratch and must equal the sum of counts/t*.tsv. Then flank5mb_phr_call.sbatch -> calls/k<k>.{calls.tsv,per_window.tsv,caller.log}.
# usage: sbatch -a 0..K-1 chunk.sbatch OUT NT K
set -euxo pipefail
O=$1; NT=$2; K=$3; k=$SLURM_ARRAY_TASK_ID; P=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb; S=$P/sat5mb
BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
echo "[$(date -Is)] start chunk $k of $K on $(hostname), cpus $SLURM_CPUS_PER_TASK"
mkdir -p /scratch/guarracino/tmp/phrs; W=$(mktemp -d /scratch/guarracino/tmp/phrs/full5mb.k$k.XXXX)
trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT
mkdir $W/in; awk -v k=$k '$2 == k {print $1}' $O/chunks.tsv > $W/T; echo "targets $(wc -l < $W/T)"
[ $(ls $O/counts/t*.tsv | wc -l) -eq $NT ] || { echo "ERROR count files $(ls $O/counts/t*.tsv | wc -l), expected $NT"; exit 1; }
ns=0; nr=0
while read x; do b=$(echo "$x" | tr ':@#-' '____').paf.gz
  if [ -s $S/paf_F001_fixed/$b ]; then ln -s $S/paf_F001_fixed/$b $W/in/own_$b; ns=$((ns + 1))
  elif [ -s $S/paf_rev_F001_fixed/$b ] && [ -s $S/paf_oth_F001/$b ]; then ln -s $S/paf_rev_F001_fixed/$b $W/in/rev_$b; ln -s $S/paf_oth_F001/$b $W/in/oth_$b; nr=$((nr + 1))
  else echo "ERROR no PAF for $x"; exit 1; fi; done < $W/T
echo "own PAFs: saturated targets $ns, other targets $nr (rev + oth)"
exp=$(awk -v k=$k '$1 == k {s += $2} END {print s + 0}' $O/counts/t*.tsv)
find $O/revshard/k$k -name "*.paf.gz" | sort | xargs zcat | awk -v c=$W/shard.n '{print; n++} END {print n + 0 > c}' | $BGZ -@ 4 > $W/in/shard_k$k.paf.gz
got=$(cat $W/shard.n)
echo "shard k$k records: copied $got, expected $exp"; [ "$got" -eq "$exp" ] || { echo "ERROR shard count differs"; exit 1; }
bash $S/flank5mb_phr_call.sbatch --paf-dir $W/in --sequences $W/T --fai $P/hprcv2.telo_5Mb_trimmed.clean28.fa.gz.fai --max 5000000 \
  --impg /gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg \
  --caller $P/check/mask/find-multichr-regions-incremental.py --out $O/calls/k$k
echo "[$(date -Is)] done chunk $k"
