#!/bin/bash
#SBATCH -J peddirect -p tux -x tux05 -c 48 --mem=110G -t 6:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/logs/direct.%x.%j.log
set -euxo pipefail
T=$1; J=$2; MM=/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2
D=/scratch/guarracino/tmp/phrs/direct.$T.$SLURM_JOB_ID; mkdir -p $D /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/direct
time /moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/scripts/direct_scan.py $T /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/inputs/${J}_joint.query.fa /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/inputs/${J}_joint.target.fa $D $MM 48 /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/direct/$T.tsv
tail -n 2 $D/a.log $D/b.log; rm -r /scratch/guarracino/tmp/phrs/direct.$T.$SLURM_JOB_ID
