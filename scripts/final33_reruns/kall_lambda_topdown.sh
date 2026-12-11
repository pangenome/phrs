#!/bin/bash
# Run the pending tasks of the mash array (Slurm 2978607, kfinal33, ascending) on lambda01 from the top down, with the
# same script, arguments and PARTS. The array script skips a task whose out/q{c}_p{p}.tsv exists and writes .part then
# renames, so the Slurm task later skips what we did here. We stop before task t when the Slurm log of task t-GAP exists
# (GAP 60 tasks is about 2 h of the array at 15 tasks in parallel, the longest task took 33 min).
# usage (lambda01): nohup setsid bash kall_lambda_topdown.sh FIRST PARALLEL > LOG 2>&1 &
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; FIRST=$1; P=$2; GAP=60
export D GAP PARTS=$D/kfinal33/parts
run () {
  t=$1
  if [ -e $D/logs/kall.2978607_$((t - GAP)).log ]; then echo "[$(date -Is)] stop at $t: Slurm reached $((t - GAP))"; exit 255; fi
  echo "[$(date -Is)] start task $t"
  SLURM_ARRAY_TASK_ID=$t SLURM_ARRAY_JOB_ID=lambda01 bash $D/kmerall_chunk_set.sbatch $D/kfinal33/run 1 5000 10 > $D/logs/kall.lambda01_$t.log 2>&1
  rc=$?; echo "[$(date -Is)] end task $t rc $rc"; [ $rc -eq 0 ] || exit 255
}
export -f run
echo "[$(date -Is)] lambda01 top-down from $FIRST, $P tasks at a time, 8 threads each, gap $GAP, PARTS $PARTS"
seq $FIRST -1 1 | xargs -P $P -I{} bash -c 'run {}'
