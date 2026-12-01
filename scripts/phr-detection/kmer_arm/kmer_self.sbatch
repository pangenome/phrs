#!/bin/bash
#SBATCH -J kmer_self
#SBATCH -p allnodes
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 00:40:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%A_%a.log
# Same-flank duplication only (no reference): task i of K takes the flanks on lines i, i+K, ... of the .fai, cuts windows (telomere first), mash sketch, mash dist among the windows of the task,
# kmer_reduce.py self keeps the pairs of the same flank >= 3 windows apart. out: kmer/TAG/self/self_i.tsv
# usage: sbatch --array=1-K%N kmer_self.sbatch TAG FASTA WINDOW K
set -euxo pipefail
TAG=$1; F=$2; W=$3; K=$4; i=$SLURM_ARRAY_TASK_ID; D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; O=$D/$TAG/self; mkdir -p $O
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/zpvpvr4lmqlsb07lcapwjjh4ybp1cba6-mash-2.1/bin:$PATH
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3; S=$D/scripts
W0=/scratch/$USER/tmp/phrs/kmer_self.$SLURM_ARRAY_JOB_ID.$i; mkdir -p $W0; trap 'rm -rf $W0' EXIT
[ -s $O/self_$i.tsv ] && { echo "exists, skip"; exit 0; }
date; hostname; echo "tag $TAG chunk $i of $K window $W"
awk -v i=$i -v k=$K '(NR - i) % k == 0 {print $1}' $F.fai > $W0/names
$PY $S/kmer_windows.py $F $W0/names $W $W0/q.fa
grep '>' $W0/q.fa | tr -d '>' > $W0/qlist
mash sketch -k 21 -s 1000 -i -p 2 -o $W0/q $W0/q.fa
mash dist -p 2 -d 0.05 $W0/q.msh $W0/q.msh | $PY $S/kmer_reduce.py $W0/qlist $W0/self.tsv self 3
cp $W0/self.tsv $O/self_$i.tsv; date
