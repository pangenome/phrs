#!/bin/bash
# Run the pending tasks of the 5 Mb wfmash array (Slurm 2973097, ascending) on lambda01 from the top down, with the same
# script and arguments. The array script skips a task whose .paf.gz exists and writes .part then renames, so the Slurm
# task later skips what we did here. We stop before task t when the Slurm log of task t-GAP exists, so the two never
# meet (GAP 500 tasks is about 2 h of the array at 38 tasks in parallel, the longest task took 56 min).
# usage (lambda01): nohup setsid bash sat5oth_lambda_topdown.sh FIRST PARALLEL > LOG 2>&1 &
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb; FIRST=$1; P=$2; GAP=500
export D GAP
cd $D
run () {
  t=$1
  if [ -e $D/logs/oth.2973097_$((t - GAP)).log ]; then echo "[$(date -Is)] stop at $t: Slurm reached $((t - GAP))"; exit 255; fi
  echo "[$(date -Is)] start task $t"
  SLURM_ARRAY_TASK_ID=$t SLURM_CPUS_PER_TASK=16 bash $D/flank5mb_wfmash_split.sbatch --flanks /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/hprcv2.telo_5Mb_trimmed.clean28.fa.gz \
    --targets sat5mb.others.txt --parts 16 --parallel 4 --out-dir $D/paf_oth_F001 --stage /scratch/guarracino/tmp/phrs/stage5mb \
    --queries $D/sat5mb.others.txt --extra "-F 0.01" > $D/logs/oth.lambda01_$t.log 2>&1
  rc=$?; echo "[$(date -Is)] end task $t rc $rc"; [ $rc -eq 0 ] || exit 255
}
export -f run
echo "[$(date -Is)] lambda01 top-down from $FIRST, $P tasks at a time, 16 threads each, gap $GAP"
seq $FIRST -1 1 | xargs -P $P -I{} bash -c 'run {}'
