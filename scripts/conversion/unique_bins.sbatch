#!/bin/bash
#SBATCH -J uniqbins -c 1 --mem=6G -t 1:00:00 -p allnodes
#SBATCH -x octopus02,octopus05,octopus06,octopus07,tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/conv_threshold_check/logs/uniqbins.%a.%A.log
# usage: sbatch --array=1-100 unique_bins.sbatch
set -euxo pipefail
N=$SLURM_ARRAY_TASK_ID; P=/moosefs/guarracino/HPRCv2/PHR_III; H=$P/final33_reruns/conv_threshold_check; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; ST=$(ls -d /gnu/store/*samtools-1.19*/bin/samtools | head -1); export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
hostname; date; [ ! -e $H/uniqbins/$N.tsv ]; W=/scratch/guarracino/tmp/phrs/uniqbins.$SLURM_JOB_ID; mkdir -p $W $H/uniqbins; trap 'rc=$?; rm -r $W; echo "exit status $rc"' EXIT
awk -v n=$N 'NR % 100 == n % 100' $P/pggb_final33/keep18794.txt > $W/l.txt; wc -l < $W/l.txt
$ST faidx -r $W/l.txt $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz | $PY $H/unique_bins.py $W/o.tsv
cp $W/o.tsv $H/uniqbins/$N.tsv; date
