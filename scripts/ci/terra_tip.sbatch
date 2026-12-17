#!/bin/bash
#SBATCH -J terra
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 06:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus07
# TERRA section inputs: composition of the first 50 kb of all 18,827 windows (final set = subset, chosen later) and
# same-arm alignability of the CHM13 chr9 p and q windows on the submitted (march) and final PAFs.
# usage: sbatch -o LOG terra_tip.sbatch REPO OUTDIR
set -euxo pipefail
REPO=$1; OUT=$2
P=/moosefs/guarracino/HPRCv2/PHR_III
FA=$P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
KEEP=$P/pggb_final33/keep18794.txt
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
ST=/gnu/store/02z0lccy5klz70a7z2d5fdaaljp3w3jz-samtools-1.19/bin/samtools
log () { echo "[$(date '+%F %T %Z')] $*"; }
[ ! -e $OUT ] || { log "ERROR $OUT exists, never overwrite"; exit 1; }
W=/scratch/guarracino/tmp/phrs/terra.$SLURM_JOB_ID; mkdir -p $W
trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "host $(hostname), /scratch free $(df --output=avail -BG /scratch | tail -1), repo $REPO, out $OUT"
cp $FA $FA.fai $FA.gzi $W/
awk -F'\t' '$2 != 500000 {bad++} END {print NR" windows, "bad+0" not 500,000 bp"; exit (bad > 0)}' $W/$(basename $FA).fai
awk -F'\t' '{if ($1 ~ /_parm$/) print $1":1-50000"; else print $1":450001-500000"}' $W/$(basename $FA).fai > $W/regions.txt
log "regions $(wc -l < $W/regions.txt)"
$ST faidx -r $W/regions.txt $W/$(basename $FA) > $W/segments.fa
log "segments $(grep -c '>' $W/segments.fa)"
$PY $REPO/scripts/ci/terra_tip_composition.py $W/segments.fa $W/composition.tsv 16
for set in march final; do
  for w in CHM13_0_chr9_150115025_150615024_chr9_qarm CHM13_0_chr9_3488_503487_chr9_parm; do
    if [ $set = march ]; then f=$P/all-vs-all.1Mb.p95/hprcv2.1Mb.telo_500kb_trimmed.all-vs-$w.paf.gz; k=-
    else f=$P/flank5mb/xpF/pafset_allF001/hprcv2.1Mb.telo_500kb_trimmed.all-vs-$w.paf.gz; k=$KEEP; fi
    $PY $REPO/scripts/ci/terra_alignability.py $f $k 2 8 24 28 | sed "s/^/$set\t/" >> $W/alignability.tsv
  done
done
mkdir -p $OUT.part && cp $W/composition.tsv $W/alignability.tsv $W/regions.txt $OUT.part/ && mv $OUT.part $OUT
log "done: $(ls $OUT | tr '\n' ' ')"
