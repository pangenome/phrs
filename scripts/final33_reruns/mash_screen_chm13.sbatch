#!/bin/bash
#SBATCH -J mscreen
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 6:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus07
# Alignment-free check of subtelomeric sharing (Methods "mash", letter R3 point 6), rerun on the submission flank set
# (hprcv2.1Mb.telo_500kb_trimmed, 18,827 flanks; the final 18,794 are a subset, selected in mash_screen_summary.py).
# Task i sketches flanks i*1000 .. i*1000+999 of the .fai (mash sketch -i -k 21 -s 100000) and screens the sketch against
# each of the 25 CHM13 v2.0 contigs streamed as sequence (mash screen, every query with >= 1 shared hash is printed).
# usage: sbatch --array=0-18 mash_screen_chm13.sbatch OUTDIR
set -euxo pipefail
O=$1; i=$SLURM_ARRAY_TASK_ID; N=1000
log () { echo "[$(date '+%F %T %Z')] $*"; }
B=/moosefs/guarracino/HPRCv2/PHR_III; FA=$B/hprcv2.1Mb.telo_500kb_trimmed.fa.gz; REF=$B/trimmed-assemblies/chm13v2.0_maskedY_rCRS.fa.PanSN.trimmed.fa.gz
M=/moosefs/guarracino/condatools/mash/2.3/bin/mash; ST=/moosefs/guarracino/condatools/samtools/1.22.1/bin/samtools
W=/scratch/guarracino/tmp/phrs/ms${SLURM_ARRAY_JOB_ID}_$i; mkdir -p $W $O/screen; trap "rm -r $W" EXIT
log "host $(hostname); task $i; flanks $FA ($(wc -l < $FA.fai) in .fai); reference $REF ($(wc -l < $REF.fai) contigs); $($M --version)"
cut -f1 $FA.fai | sed -n "$((i * N + 1)),$((i * N + N))p" > $W/names.txt
n=$(wc -l < $W/names.txt); [ $n -gt 0 ] || { log "ERROR no flanks for task $i"; exit 1; }
log "flanks in chunk: $n ($(head -1 $W/names.txt) .. $(tail -1 $W/names.txt))"
$ST faidx -r $W/names.txt $FA > $W/q.fa
$M sketch -i -k 21 -s 100000 -p 8 -o $W/q $W/q.fa
log "sketch done: $(ls -l $W/q.msh | awk '{print $5}') bytes"
for c in $(cut -f1 $REF.fai); do
  $ST faidx $REF "$c" > $W/ref.fa
  s=${c##*#}; s=${s%%:*}
  $M screen -p 8 $W/q.msh $W/ref.fa > $W/$s.tsv
  log "contig $c: $(wc -l < $W/$s.tsv) of $n flanks share >= 1 hash"
  cp $W/$s.tsv $O/screen/chunk$i.$s.tsv
done
cp $W/names.txt $O/screen/chunk$i.names.txt
log "done task $i"
