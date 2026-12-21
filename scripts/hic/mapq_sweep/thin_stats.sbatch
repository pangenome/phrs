#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=40G
#SBATCH -t 6:00:00
#SBATCH -x octopus02,octopus05,octopus06,octopus07
# Thin SOURCE to the depth of TARGET (thin_mcool.py), then the paper's balance and contact statistics (rebalance_stats.sbatch).
# usage: sbatch --export=... thin_stats.sbatch SAMPLE SOURCE TARGET BED DOMAINS FAI MATCH SEED "BALANCE_ARGS" OUT
set -euxo pipefail
X=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33; W=/scratch/guarracino/tmp/phrs/thin.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT; date; hostname
/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 $X/mapq_sweep_scripts/thin_mcool.py --source $2 --target $3 --bed $4 --match $7 --seed $8 --out $W/thin.mcool
for r in 50000 20000; do /moosefs/guarracino/condatools/hicexplorer/3.7.4/bin/cooler balance $9 $W/thin.mcool::resolutions/$r; done
bash $X/rebalance_stats.sbatch --sample $1 --mcool $W/thin.mcool --fai $6 --domains $5 --balance-args "$9" --out ${10}
date; echo done
