#!/bin/bash
#SBATCH -J pedlast -c 8 --mem=30G -t 0:30:00 -p allnodes -x tux05,octopus02,octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/logs/last_runs.%j.log
set -euxo pipefail
C=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp; T=/scratch/guarracino/tmp/phrs/last.$SLURM_JOB_ID; mkdir -p $T
/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 $C/scripts/last_runs.py $C/direct/Fig5_pedigree_runs.tsv $T /gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2 > $C/direct/last_runs.tsv
rm -r $T
