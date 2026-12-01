#!/bin/bash
#SBATCH -J kmer_chunk
#SBATCH -p allnodes
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 04:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%A_%a.log
# Task i of K: flanks on lines i, i+K, ... of the .fai -> windows -> mash sketch -> distance to the reference windows (other samples) and to the other windows of the same flank.
# usage: sbatch --array=1-K%N kmer_chunk.sbatch TAG FASTA WINDOW K [NAMES_FILE OUT_NAME]     out: kmer/TAG/out/chunk_i.{ref,self}.tsv
#   with NAMES_FILE (flank names, relative to kmer/): those flanks only, output OUT_NAME.{ref,self}.tsv (use --array=1); NAMES_FILE '' and OUT_NAME - keep the array mode;
#   7th argument noself skips the same-flank stage (done by kmer_self.sbatch), the done marker is then OUT_NAME.ref.tsv
set -euxo pipefail
TAG=$1; F=$2; W=$3; K=$4; NF=${5:-}; i=$SLURM_ARRAY_TASK_ID; ON=${6:-chunk_$i}; [ "$ON" = - ] && ON=chunk_$i; SELF=${7:-self}; D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; O=$D/$TAG; mkdir -p $O/out
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/zpvpvr4lmqlsb07lcapwjjh4ybp1cba6-mash-2.1/bin:$PATH
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3; S=$D/scripts
W0=/scratch/$USER/tmp/phrs/kmer_chunk.$SLURM_ARRAY_JOB_ID.$i; mkdir -p $W0; trap 'rm -rf $W0' EXIT
M=$O/out/$ON.self.tsv; [ $SELF = noself ] && M=$O/out/$ON.ref.tsv; [ -s $M ] && { echo "exists, skip"; exit 0; }
date; hostname; echo "tag $TAG chunk $i of $K window $W"
if [ -n "$NF" ]; then cp $D/$NF $W0/names; else awk -v i=$i -v k=$K '(NR - i) % k == 0 {print $1}' $F.fai > $W0/names; fi
$PY $S/kmer_windows.py $F $W0/names $W $W0/q.fa
grep '>' $W0/q.fa | tr -d '>' > $W0/qlist
mash sketch -k 21 -s 1000 -i -p 8 -o $W0/q $W0/q.fa
cp $O/ref.msh $W0/ref.msh
date; mash dist -p 8 -d 0.05 $W0/ref.msh $W0/q.msh | $PY $S/kmer_reduce.py $W0/qlist $W0/ref.tsv ref
cp $W0/ref.tsv $O/out/$ON.ref.tsv
if [ $SELF != noself ]; then date; mash dist -p 8 -d 0.05 $W0/q.msh $W0/q.msh | $PY $S/kmer_reduce.py $W0/qlist $W0/self.tsv self 3; cp $W0/self.tsv $O/out/$ON.self.tsv; fi; date
