#!/bin/bash
#SBATCH -J f33conv
#SBATCH -c 1
#SBATCH --mem=12G
#SBATCH -t 08:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Gene-conversion scans on one chunk of PAFs: conversion_scan.py (2 kb bins, defaults) and conversion_sites.py (base level,
# defaults), on the same files as the published runs: chunk N of K = list lines N, N+K, ... (conversion_scan.sbatch and
# conversion_sites.py --chunk N/K). MODE march = published input (regression), final = 18,794 flanks, queries among them.
# usage: sbatch --array=1-200%P -o LOG conv.sbatch MODE OUTDIR     (OUTDIR/scan, OUTDIR/sites, OUTDIR/logs)
set -euxo pipefail
MODE=$1; OUT=$2; K=200; N=$SLURM_ARRAY_TASK_ID; R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
export PYTHONPATH=/gnu/store/3kjr470qlch3hb5m6qddgid01fhk6cn8-python-numpy-1.26.4/lib/python3.11/site-packages
TIME=/gnu/store/jfl4r41flscb35k79dglqma7faqnzs70-time-1.9/bin/time
log () { echo "[$(date '+%F %T %Z')] $*"; }
KEEP=-; [ $MODE = final ] && KEEP=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/keep18794.txt
[ $MODE = march ] || [ $MODE = final ] || { log "ERROR mode $MODE"; exit 2; }
for f in $OUT/scan/chunk_$N.bins.tsv $OUT/sites/chunk_$N.tracts.tsv; do [ ! -e $f ] || { log "ERROR $f exists, never overwrite"; exit 1; }; done
free=$(df --output=avail -BG /scratch | tail -1 | tr -dc 0-9)
log "host $(hostname), mode $MODE, chunk $N/$K, keep $KEEP, /scratch free ${free} GB, python $($PY --version), numpy $($PY -c 'import numpy; print(numpy.__version__)')"
[ $free -ge 20 ] || { log "ERROR less than 20 GB free on /scratch"; exit 1; }
W=/scratch/guarracino/tmp/final33_reruns/conv.$MODE.$SLURM_ARRAY_JOB_ID.$N; mkdir -p $W
trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
awk -v n=$N -v k=$K '(NR - n) % k == 0' $R/lists/$MODE.list > $W/src.txt
bash $R/scripts/stage_pafs.sh $W/src.txt $KEEP $W/paf 1
while read f; do echo $W/paf/$(basename $f); done < $W/src.txt > $W/local.txt
cd $W
t0=$(date +%s); $TIME -v $PY $R/scripts/conversion_scan.py --list $W/local.txt --out $W/chunk_$N 2> scan.log
log "conversion_scan.py $(( $(date +%s) - t0 )) s; $(grep -E 'Maximum resident' scan.log)"
t0=$(date +%s); $TIME -v $PY $R/scripts/conversion_sites.py --list $W/local.txt --out $W/sites_chunk_$N 2> sites.log
log "conversion_sites.py $(( $(date +%s) - t0 )) s; $(grep -E 'TOTAL|Maximum resident' sites.log | tr '\n' ' ')"
mkdir -p $OUT/scan $OUT/sites $OUT/logs
for s in bins tracts; do cp chunk_$N.$s.tsv $OUT/scan/.chunk_$N.$s.tsv && mv $OUT/scan/.chunk_$N.$s.tsv $OUT/scan/chunk_$N.$s.tsv; done
for s in tracts power; do cp sites_chunk_$N.$s.tsv $OUT/sites/.chunk_$N.$s.tsv && mv $OUT/sites/.chunk_$N.$s.tsv $OUT/sites/chunk_$N.$s.tsv; done
cp scan.log $OUT/logs/scan_chunk_$N.log; cp sites.log $OUT/logs/sites_chunk_$N.log; [ -f $W/paf.counts ] && cp $W/paf.counts $OUT/logs/staged_chunk_$N.counts
log "done chunk $N"
