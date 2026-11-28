#!/bin/bash
#SBATCH -J ks_all
#SBATCH -p compute
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 08:00:00
#SBATCH -o logs/%x.%A_%a.log
# KaryoScope annotation (HKS_human_CHM13_v2, smoothed BEDs) of all telomere-anchored 500 kb flanks of the PHR call, on gemini,
# in K chunks of whole flanks (task i takes the flanks on lines i, i+K, ... of the .fai). Same call as karyoscope_flanks.sbatch.
# Usage (in /scratch/aguarracino/tmp/phrs/ks_all): sbatch --array=1-K%N karyoscope_flanks_array.sbatch IN.fa.gz K
# out: out/chunk_i/<prefix>.HKS_human_CHM13_v2.<feature set>.smoothed.bed
set -euxo pipefail
IN=$1; K=$2; i=$SLURM_ARRAY_TASK_ID
E=/tgen_labs/barthel/software/miniforge3_new/envs/karyoscope/bin
DB=/tgen_labs/barthel/software/github/barthel/KaryoScope/resources/registry
export PATH=$E:$PATH
date; hostname; karyoscope --version; samtools --version | head -1
W=chunks/chunk_$i; O=out/chunk_$i; mkdir -p chunks out
awk -v i=$i -v k=$K '(NR - i) % k == 0 {print $1}' $IN.fai > $W.names
samtools faidx $IN -r $W.names > $W.fa
echo "chunk $i of $K: $(grep -c '>' $W.fa) flanks, $(grep -v '>' $W.fa | tr -d '\n' | wc -c) bp"
karyoscope -v annotate -i $W.fa -o $O --db-root "$DB" --db HKS_human_CHM13_v2 -t 16 --no-bgzip --no-keep-presmoothed
ls -la $O; wc -l $O/*.bed; date
