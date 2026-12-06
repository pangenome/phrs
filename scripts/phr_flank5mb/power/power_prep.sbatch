#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
# R1-M8 detection power: task i prepares condition i of CONDITIONS (dir, arm, L, D, mode) with spike_prep.sbatch (donor 16q,
# 40 targets, seed 20261205).
# usage: sbatch --array=1-N power_prep.sbatch CONDITIONS_TSV
set -euxo pipefail
IFS=$'\t' read -r O ARM L D MODE < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $1)
[ -n "$MODE" ] || { echo "ERROR no line $SLURM_ARRAY_TASK_ID in $1"; exit 1; }
bash $(dirname $1)/../scripts/spike_prep.sbatch $O $ARM chr16_q $L $D $MODE 40 20261205
