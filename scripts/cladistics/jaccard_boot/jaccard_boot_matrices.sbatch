#!/bin/bash
#SBATCH -p allnodes
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 12:00:00
#SBATCH -x octopus07
#SBATCH -J jacboot
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/jaccard_boot/jacboot.%j.log
# Bootstrap arm matrices for reviewer point D-M9 (see jaccard_boot_matrices.py). usage: sbatch jaccard_boot_matrices.sbatch SCRIPT_DIR
set -euxo pipefail
G=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33; O=$G/jaccard_boot; W=/scratch/guarracino/tmp/phrs/jacboot.$SLURM_JOB_ID
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16
mkdir -p $W; echo "host $(hostname) start $(date -Is) script md5 $(md5sum < $1/jaccard_boot_matrices.py)"
$PY $1/jaccard_boot_matrices.py $G/pggb/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz.6e0e250.11fba48.645f51d.smooth.final.similarity.tsv.gz \
  $G/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz.fai $G/communities/arm.dist_matrix.tsv 1000 $W/arm_boot.tsv.gz
cp $W/arm_boot.tsv.gz $O/; md5sum $O/arm_boot.tsv.gz; echo "end $(date -Is)"
