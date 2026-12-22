#!/bin/bash
#SBATCH -J peddprof -c 48 --mem=110G -t 3:00:00 -p tux -x tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/logs/dprof.%j.log
set -euxo pipefail
export MM=/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2 TMPD=/scratch/guarracino/tmp/phrs/dprof.$SLURM_JOB_ID; mkdir -p $TMPD
time /moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/scripts/direct_profile.py $1
tail -2 $TMPD/log; rm -r /scratch/guarracino/tmp/phrs/dprof.$SLURM_JOB_ID
