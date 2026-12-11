#!/bin/bash
#SBATCH -J kall
#SBATCH -p allnodes
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 01:20:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%A_%a.log
# Task t of a round = query chunk c = (t-1)/P+1 (lines (c-1)*N+1 .. c*N of RDIR/rROUND/query.tsv) x target part p = (t-1)%P+1:
# windows -> mash sketch -> mash dist -d 0.05 part_p.msh (staged once per node, flock) -> kmer_reduce_all.py -> RDIR/rROUND/out/q{c}_p{p}.tsv
# Set version (2026-12-09): target parts from PARTS (env, default kall/parts).
# usage: PARTS=... sbatch --export=ALL --array=1-T kmerall_chunk_set.sbatch RDIR ROUND N P
set -euxo pipefail
RD=$1; R=$2; N=$3; P=$4; t=$SLURM_ARRAY_TASK_ID; c=$(( (t - 1) / P + 1 )); p=$(( (t - 1) % P + 1 ))
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; F=/moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/zpvpvr4lmqlsb07lcapwjjh4ybp1cba6-mash-2.1/bin:$PATH
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
O=$RD/r$R/out/q${c}_p$p.tsv; [ -s $O ] && { echo "exists, skip"; exit 0; }
W0=/scratch/$USER/tmp/phrs/kall.$SLURM_ARRAY_JOB_ID.$t; mkdir -p $W0; trap 'rm -rf $W0' EXIT
date; hostname; echo "round $R task $t: query chunk $c (lines $(( (c - 1) * N + 1 ))-$(( c * N ))), target part $p of $P"
sed -n "$(( (c - 1) * N + 1 )),$(( c * N ))p" $RD/r$R/query.tsv > $W0/wl; wc -l < $W0/wl
$PY $D/scripts/kmer_pick_windows.py $F $W0/wl 5000 $W0/q.fa
grep '>' $W0/q.fa | tr -d '>' > $W0/qlist
mash sketch -k 21 -s 1000 -i -p 8 -o $W0/q $W0/q.fa
PD=${PARTS:-$D/kall/parts}; echo "PARTS $PD"; T=$PD/part_$p.msh; ST=/scratch/$USER/tmp/phrs/kall_$(echo $PD | md5sum | cut -c1-8)_part_$p.msh; SZ=$(stat -c %s $T)
( flock 9; [ -s $ST ] && [ $(stat -c %s $ST) = $SZ ] || { cp $T $ST.part; mv $ST.part $ST; } ) 9> $ST.lock
[ $(stat -c %s $ST) = $SZ ] || { echo "ERROR staged part size differs"; exit 1; }
date; mash dist -p 8 -d 0.05 $ST $W0/q.msh | $PY $D/scripts/kmer_reduce_all.py $W0/qlist $W0/out.tsv
cp $W0/out.tsv $O.part; mv $O.part $O; date
