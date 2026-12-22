#!/bin/bash
#SBATCH -J donorarms -c 1 --mem=10G -t 3:00:00 -p allnodes
#SBATCH -x octopus02,octopus05,octopus06,octopus07,tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/conv_threshold_check/logs/donor_arms.%a.%A.log
set -euxo pipefail
N=$SLURM_ARRAY_TASK_ID; R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; H=$R/conv_threshold_check; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
hostname; date; [ ! -e $H/donor_arms/$N.tsv ]; W=/scratch/guarracino/tmp/phrs/donor_arms.$SLURM_JOB_ID; mkdir -p $W $H/donor_arms; trap 'rc=$?; rm -r $W; echo "exit status $rc"' EXIT
awk -v n=$N 'NR % 200 == n % 200' $R/lists/final.list > $W/l.txt; wc -l < $W/l.txt
$PY $H/conversion_donor_arms.py $W/l.txt /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/keep18794.txt $W/o.tsv
cp $W/o.tsv $H/donor_arms/$N.tsv; date
