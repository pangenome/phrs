#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
# R1-M8 detection power: task i aligns line i of TASKS (condition dir, target number) with spike_wfmash.sbatch (-F 0.01, 16 query
# lists, 4 at a time), as in the final set.
# usage: sbatch --array=1-N%M power_wf.sbatch TASKS_TSV ORIG_FA_GZ
set -euxo pipefail
IFS=$'\t' read -r O K < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $1)
[ -n "$K" ] || { echo "ERROR no line $SLURM_ARRAY_TASK_ID in $1"; exit 1; }
SLURM_ARRAY_TASK_ID=$K bash $(dirname $1)/../scripts/spike_wfmash.sbatch --orig $2 --mod $O/spike.mod.fa.gz --qorig $O/spike.queries_orig.txt \
  --qmod $O/spike.mod.txt --targets $O/spike.targets.txt --out-dir $O/paf --parts 16 --parallel 4 --extra "-F 0.01"
