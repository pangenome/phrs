#!/bin/bash
#SBATCH -J kmer_ref
#SBATCH -p allnodes
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 02:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%j.log
# Reference sketches for the k-mer arm analysis: per arm N_REF clean flanks of different samples (not the 28 wrong joins), cut into windows, mash sketch.
# usage: sbatch kmer_ref.sbatch TAG FASTA WINDOW [N_REF=20]     out: kmer/TAG/ref.names ref.fa.gz-less ref.msh
set -euxo pipefail
TAG=$1; F=$2; W=$3; N=${4:-20}; D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; O=$D/$TAG; mkdir -p $O $D/logs
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/zpvpvr4lmqlsb07lcapwjjh4ybp1cba6-mash-2.1/bin:$PATH
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3; K=$D/scripts
W0=/scratch/$USER/tmp/phrs/kmer_ref.$SLURM_JOB_ID; mkdir -p $W0; trap 'rm -rf $W0' EXIT
date; hostname; mash --version; echo "tag $TAG fasta $F window $W refs per arm $N"
$PY $K/kmer_pick_ref.py $F.fai $K/exclude28.tsv $N $O/ref.names
$PY $K/kmer_windows.py $F $O/ref.names $W $W0/ref.fa
mash sketch -k 21 -s 1000 -i -p 8 -o $O/ref $W0/ref.fa
grep -c '>' $W0/ref.fa > $O/ref.nwin; cat $O/ref.nwin; ls -la $O; date
