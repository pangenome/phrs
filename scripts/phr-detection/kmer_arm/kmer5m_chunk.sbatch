#!/bin/bash
#SBATCH -J kmer5m
#SBATCH -p allnodes
#SBATCH -c 8
#SBATCH --mem=40G
#SBATCH -t 01:20:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%A_%a.log
# One chunk of a kmer5m round: lines (i-1)*N+1 .. i*N of RDIR/rROUND/query.tsv -> windows of the 5 Mb flanks -> mash sketch -> distance to the
# 5 Mb reference windows (other samples, d <= 0.05) -> kmer_reduce.py ref -> RDIR/rROUND/out/chunk_i.ref.tsv. The reference sketch is copied
# once per node to /scratch (flock).
# usage: sbatch --array=1-T kmer5m_chunk.sbatch RDIR ROUND N
set -euxo pipefail
RD=$1; R=$2; N=$3; i=$SLURM_ARRAY_TASK_ID; D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; S=$D/scripts
F5=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/hprcv2.telo_5Mb_trimmed.clean28.fa.gz; REF=$D/k5m_ref/ref.msh
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/zpvpvr4lmqlsb07lcapwjjh4ybp1cba6-mash-2.1/bin:$PATH
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
O=$RD/r$R/out/chunk_$i.ref.tsv; [ -s $O ] && { echo "exists, skip"; exit 0; }
W0=/scratch/$USER/tmp/phrs/kmer5m.$SLURM_ARRAY_JOB_ID.$i; mkdir -p $W0; trap 'rm -rf $W0' EXIT
date; hostname; echo "round $R chunk $i lines $(( (i - 1) * N + 1 ))-$(( i * N ))"
sed -n "$(( (i - 1) * N + 1 )),$(( i * N ))p" $RD/r$R/query.tsv > $W0/wl; wc -l < $W0/wl
$PY $S/kmer_pick_windows.py $F5 $W0/wl 5000 $W0/q.fa
grep '>' $W0/q.fa | tr -d '>' > $W0/qlist
mash sketch -k 21 -s 1000 -i -p 8 -o $W0/q $W0/q.fa
SR=/scratch/$USER/tmp/phrs/k5m_ref.msh; SZ=$(stat -c %s $REF)
( flock 9; [ -s $SR ] && [ $(stat -c %s $SR) = $SZ ] || { cp $REF $SR.part; mv $SR.part $SR; } ) 9> /scratch/$USER/tmp/phrs/k5m_ref.lock
[ $(stat -c %s $SR) = $SZ ] || { echo "ERROR staged reference size differs"; exit 1; }
date; mash dist -p 8 -d 0.05 $SR $W0/q.msh | $PY $S/kmer_reduce.py $W0/qlist $W0/ref.tsv ref
cp $W0/ref.tsv $O.part; mv $O.part $O; date
