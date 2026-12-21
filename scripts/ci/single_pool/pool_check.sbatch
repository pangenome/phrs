#!/bin/bash
#SBATCH -J poolscan
#SBATCH -p workers,tux
#SBATCH -c 24
#SBATCH --mem=60G
#SBATCH -t 6:00:00
#SBATCH -x octopus02,octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pool_test/slurm-%x-%j.log
# usage: sbatch pool_scan.sbatch COMMUNITY
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; O=$P/pool_test; [ ! -e $O/check_$1.tsv ]; hostname
W=/scratch/guarracino/tmp/phrs/pool.$SLURM_JOB_ID; mkdir -p $W; trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 /moosefs/guarracino/condatools/hicexplorer/3.7.4/bin/python3 $O/pool_check.py $1 $O/assign.tsv $P/pggb_final33/keep18794.txt $P/flank5mb/xpF/pafset_allF001 24 > $W/o.tsv
wc -l $W/o.tsv; cp $W/o.tsv $O/check_$1.tsv
