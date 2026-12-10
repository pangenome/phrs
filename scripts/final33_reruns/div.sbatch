#!/bin/bash
#SBATCH -J f33div
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 08:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Allelic vs paralogous divergence (hprc_heterolog_divergence.py) and per-arm ratio curves (telomere_end_ratio_curves.py)
# on one PAF set staged to node /scratch. MODE march = the published input (all-vs-all.1Mb.p95, regression),
# MODE final = the -F 0.01 PAFs of the 18,794 final flanks, records with a query among them (as w500final33).
# usage: sbatch -o LOG div.sbatch MODE OUTDIR
set -euxo pipefail
MODE=$1; OUT=$2; R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
TIME=/gnu/store/jfl4r41flscb35k79dglqma7faqnzs70-time-1.9/bin/time
log () { echo "[$(date '+%F %T %Z')] $*"; }
KEEP=-; [ $MODE = final ] && KEEP=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/keep18794.txt
[ $MODE = march ] || [ $MODE = final ] || { log "ERROR mode $MODE"; exit 2; }
[ ! -e $OUT ] || { log "ERROR $OUT exists, never overwrite"; exit 1; }
free=$(df --output=avail -BG /scratch | tail -1 | tr -dc 0-9)
log "host $(hostname), mode $MODE, list $R/lists/$MODE.list ($(wc -l < $R/lists/$MODE.list) PAFs), keep $KEEP, out $OUT, /scratch free ${free} GB, python $($PY --version)"
[ $free -ge 250 ] || { log "ERROR less than 250 GB free on /scratch"; exit 1; }
W=/scratch/guarracino/tmp/final33_reruns/div.$MODE.$SLURM_JOB_ID; mkdir -p $W/out
trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
bash $R/scripts/stage_pafs.sh $R/lists/$MODE.list $KEEP $W/paf 8
cd $W/out
t0=$(date +%s); $TIME -v $PY $R/scripts/hprc_heterolog_divergence.py --pafdir $W/paf --workers 14 --out $W/out/hprc_het > hprc_het.stdout 2> hprc_het.log
log "hprc_heterolog_divergence.py $(( $(date +%s) - t0 )) s; $(grep -E 'window PAFs|done|Maximum resident' hprc_het.log | tr '\n' ' ')"
t0=$(date +%s); $TIME -v $PY $R/scripts/telomere_end_ratio_curves.py --pafdir $W/paf --workers 14 --out $W/out/telomere_end_curves > curves.stdout 2> curves.log
log "telomere_end_ratio_curves.py $(( $(date +%s) - t0 )) s; $(grep -E 'PAFs|written|Maximum resident' curves.log | tr '\n' ' ')"
[ -f $W/paf.counts ] && cp $W/paf.counts $W/out/staged.counts
mkdir -p $OUT.part && cp $W/out/* $OUT.part/ && mv $OUT.part $OUT
log "done: $(ls $OUT | tr '\n' ' ')"
