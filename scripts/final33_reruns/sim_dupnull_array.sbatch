#!/bin/bash
#SBATCH -J simdupA
#SBATCH -c 48
#SBATCH --mem=64G
#SBATCH -t 06:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Null distribution for the distance profile: 100 seeds x 3 scenarios (uniform, tipmu, tipexchange) of sim_duplication_null.py
# with 20 arm pairs, aligned as the final alignments (wfmash -p 95 -F 0.01, one run per target with --target-prefix), then
# telomere_end_ratio_curves.py (midpoint binning, as Fig. 4c) and divergence_by_distance_per_base.py (per base, by offset class).
# Array task 1-300: scenario = (task-1)/100, seed = (task-1)%100+1. The FASTA stays on node /scratch, only tables are kept.
# usage: sbatch --array=1-300%8 -o LOGDIR/simdupA.%a.%A.log sim_dupnull_array.sbatch
set -euxo pipefail
SCS=(uniform tipmu tipexchange); i=$((SLURM_ARRAY_TASK_ID - 1)); SC=${SCS[$((i / 100))]}; SEED=$((i % 100 + 1)); PAIRS=20
R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; OUT=$R/sim_dupnull/rep100/$SC.seed$SEED
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3; NP=/gnu/store/303jzcxkzci4nnlb9slmh9jcxnr7mdgs-python-numpy-1.26.2/lib/python3.11/site-packages
WF=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1); ST=$(ls -d /gnu/store/*samtools-1.19*/bin/samtools | head -1)
log () { echo "[$(date '+%F %T %Z')] $*"; }
[ ! -e $OUT ] || { log "ERROR $OUT exists, never overwrite"; exit 1; }
W=/scratch/guarracino/tmp/final33_reruns/simA.$SLURM_ARRAY_JOB_ID.$SLURM_ARRAY_TASK_ID; mkdir -p $W/paf $W/out
trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "host $(hostname), task $SLURM_ARRAY_TASK_ID, scenario $SC, seed $SEED, pairs $PAIRS, $($WF --version 2>&1 | head -1), wfmash -p 95 -F 0.01, simulator md5 $(md5sum < $R/scripts/sim_duplication_null.py | cut -c1-32)"
PYTHONPATH=$NP $PY $R/scripts/sim_duplication_null.py --scenario $SC --seed $SEED --pairs $PAIRS --profile $R/sim_dupnull/in/allelic_alignability.tsv.xz > $W/s.fa 2> $W/out/sim.log
log "simulated: md5 $(md5sum < $W/s.fa | cut -c1-32), $(tail -1 $W/out/sim.log)"
$ST faidx $W/s.fa; n=$(wc -l < $W/s.fa.fai); log "$n sequences, $(awk '{s += $2} END {print s}' $W/s.fa.fai) bp"
export WF BGZ W
cut -f1 $W/s.fa.fai | xargs -P 12 -I{} bash -c 'set -euo pipefail; o=$(echo "{}" | tr ":@#-" "____"); $WF -p 95 -F 0.01 --target-prefix "{}" -t 4 $W/s.fa --quiet 2> $W/paf/$o.err | $BGZ > $W/paf/$o.paf.gz'
m=$(ls $W/paf/*.paf.gz | wc -l); [ $m -eq $n ] || { log "ERROR $m PAFs for $n targets"; exit 1; }
log "wfmash done: $m PAFs, $(zcat $W/paf/*.paf.gz | wc -l) records"
$PY $R/scripts/telomere_end_ratio_curves.py --pafdir $W/paf --workers 14 --out $W/out/curves > $W/out/curves.stdout 2> $W/out/curves.log
log "curves: $(tail -1 $W/out/curves.log)"
cut -f1 $W/s.fa.fai > $W/keep.txt; printf "" | $BGZ > $W/nomask.tsv.gz
$PY $R/scripts/divergence_by_distance_per_base.py --pafdir $W/paf --mask $W/nomask.tsv.gz --keep $W/keep.txt --workers 14 --out $W/out/divergence_by_distance.tsv 2> $W/out/divergence_by_distance.log
log "per base: $(tail -1 $W/out/divergence_by_distance.log)"
mkdir -p $OUT.part && cp $W/out/* $OUT.part/ && mv $OUT.part $OUT
log "done: $(ls $OUT | tr '\n' ' ')"
