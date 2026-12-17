#!/bin/bash
#SBATCH -J mash_arms
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 0:30:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus07
# Arm-level mash check (Methods "mash", "all ten closest arm pairs are within-community"): one CHM13 500 kb flank per arm
# (the 46 CHM13 flanks of hprcv2.1Mb.telo_500kb_trimmed, all in the final 18,794), mash sketch -k 21 -s 20000, mash dist
# all-vs-all. Then: python3 scripts/community_rerun/partition_impact.py mash PART_A PART_B OUTDIR/chm13_arms.dist.tsv
# usage: sbatch -o LOG mash_chm13_arms.sbatch OUTDIR (OUTDIR must not exist)
set -euxo pipefail
O=$1; [ ! -e $O ] || { echo "ERROR $O exists"; exit 1; }
log () { echo "[$(date '+%F %T %Z')] $*"; }
B=/moosefs/guarracino/HPRCv2/PHR_III; FA=$B/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
M=/moosefs/guarracino/condatools/mash/2.3/bin/mash; ST=/moosefs/guarracino/condatools/samtools/1.22.1/bin/samtools
W=/scratch/guarracino/tmp/phrs/mash_arms_$SLURM_JOB_ID; mkdir -p $W; trap "rm -r $W" EXIT
log "host $(hostname); flanks $FA; $($M --version)"
grep '^CHM13#' $FA.fai | cut -f1 > $W/names.txt
log "CHM13 flanks: $(wc -l < $W/names.txt)"; [ $(wc -l < $W/names.txt) -eq 46 ] || { log "ERROR expected 46 CHM13 flanks"; exit 1; }
$ST faidx -r $W/names.txt $FA > $W/chm13.fa
$M sketch -i -k 21 -s 20000 -p 4 -o $W/chm13 $W/chm13.fa
$M dist -p 4 $W/chm13.msh $W/chm13.msh > $W/chm13_arms.dist.tsv
log "dist rows: $(wc -l < $W/chm13_arms.dist.tsv) (46 x 46 = 2116 expected)"; [ $(wc -l < $W/chm13_arms.dist.tsv) -eq 2116 ] || exit 1
mkdir -p $O.part && cp $W/names.txt $W/chm13_arms.dist.tsv $O.part/ && mv $O.part $O
log "done: $O"
