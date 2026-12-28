#!/bin/bash
#SBATCH -J f33aln
#SBATCH -c 48
#SBATCH --mem=96G
#SBATCH -t 08:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Allelic and paralogous divergence by distance from the telomere, counted per base (divergence_by_distance_per_base.py) on the -F 0.01 PAFs
# of the 18,794 final flanks staged to node /scratch, records with a query among them (as div.sbatch MODE final).
# usage: sbatch -o LOG alignability.sbatch OUTDIR
set -euxo pipefail
OUT=$1; R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
TIME=/gnu/store/jfl4r41flscb35k79dglqma7faqnzs70-time-1.9/bin/time
KEEP=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/keep18794.txt
MASK=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/mask/flanks500k.repmask.tsv.gz
log () { echo "[$(date '+%F %T %Z')] $*"; }
[ ! -e $OUT ] || { log "ERROR $OUT exists, never overwrite"; exit 1; }
free=$(df --output=avail -BG /scratch | tail -1 | tr -dc 0-9)
log "host $(hostname), list $R/lists/final.list ($(wc -l < $R/lists/final.list) PAFs), keep $KEEP, mask $MASK, out $OUT, /scratch free ${free} GB, python $($PY --version), script md5 $(md5sum $R/scripts/divergence_by_distance_per_base.py)"
[ $free -ge 250 ] || { log "ERROR less than 250 GB free on /scratch"; exit 1; }
W=/scratch/guarracino/tmp/final33_reruns/aln.$SLURM_JOB_ID; mkdir -p $W/out
trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
bash $R/scripts/stage_pafs.sh $R/lists/final.list $KEEP $W/paf 16
t0=$(date +%s); $TIME -v $PY $R/scripts/divergence_by_distance_per_base.py --pafdir $W/paf --mask $MASK --keep $KEEP --workers 44 --out $W/out/divergence_by_distance.tsv 2> $W/out/divergence_by_distance.log
log "divergence_by_distance_per_base.py $(( $(date +%s) - t0 )) s; $(grep -E 'records read|written|Maximum resident' $W/out/divergence_by_distance.log | tr '\n' ' ')"
cp $W/paf.counts $W/out/staged.counts
mkdir -p $OUT.part && cp $W/out/* $OUT.part/ && mv $OUT.part $OUT
log "done: $(ls $OUT | tr '\n' ' ')"
