#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
# R1-M8 detection power: task i calls the 40 targets of condition i of CONDITIONS from their PAFs (flank5mb_phr_call.sbatch,
# paper parameters, 500 kb) and summarises it (spike_summary.py).
# usage: sbatch --array=1-N power_call.sbatch CONDITIONS_TSV FAI IMPG CALLER
set -euxo pipefail
IFS=$'\t' read -r O ARM L D MODE < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $1)
[ -n "$MODE" ] || { echo "ERROR no line $SLURM_ARRAY_TASK_ID in $1"; exit 1; }
S=$(dirname $1)/../scripts
[ $(ls $O/paf | grep -c 'paf.gz$') -eq 40 ] || { echo "ERROR $O/paf does not hold 40 PAFs"; exit 1; }
bash /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb/flank5mb_phr_call.sbatch --paf-dir $O/paf --sequences $O/spike.targets.txt --fai $2 \
  --max 500000 --impg $3 --caller $4 --out $O/call
/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3 $S/spike_summary.py $O/spike.insert.tsv $O/spike.targets.txt $O/call.calls.tsv $MODE "${ARM} L ${L} D ${D}" | tee $O/summary.txt
