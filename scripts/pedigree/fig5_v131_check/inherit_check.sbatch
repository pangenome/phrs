#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J inherit
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/inherit.%j.log
# usage: sbatch inherit_check.sbatch VERSION CLUSTERS_TSV OUT_TSV ; see inherit_check.py (flank 5 kb)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; mkdir -p /scratch/$USER/tmp/phrs
python3 $D/corrected_release/inherit_check.py $D $1 $2 5000 /scratch/$USER/tmp/phrs/inherit.$SLURM_JOB_ID $3
