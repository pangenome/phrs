#!/bin/bash
#SBATCH -J simexact
#SBATCH -c 48
#SBATCH --mem=64G
#SBATCH -t 06:00:00
#SBATCH -p tux
#SBATCH --exclude=tux05,tux06
# As scripts/conversion/sim_scan_array.sbatch, with the exact comparison at the threshold. False calls of the conversion scan (conversion_scan.py, 2 kb bins) on data with a known answer: chromosome ends simulated by
# sim_duplication_null.py with NO exchange between arms (scenario uniform), so every converted bin is a false call, at three
# divergences between the two arms of a pair (0.89%, 0.4%, 0.2%; alleles 0.15%), plus the scenario tipexchange at 0.89%.
# 10 arm pairs x 40 haplotypes per arm (the scan needs 20 alleles and 20 copies of the other arm), aligned as the final
# alignments (wfmash -p 95 -F 0.01, one run per target). Array task 1-40: setting = (task-1)/10, seed = (task-1)%10+1.
# Kept: the bin and tract tables of all targets (xz), the PAFs of seed 1 for method benchmarks, the logs.
# usage: sbatch --array=1-40%8 -o LOGDIR/simscan.%a.%A.log sim_exact.sbatch
set -euxo pipefail
SCS=(uniform uniform uniform tipexchange); PARS=(0.0089 0.004 0.002 0.0089); i=$((SLURM_ARRAY_TASK_ID - 1)); SC=${SCS[$((i / 10))]}; PAR=${PARS[$((i / 10))]}; SEED=$((i % 10 + 1)); PAIRS=10; N=40
R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; OLD=$R/sim_scan/$SC.par$PAR.seed$SEED; OUT=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/conv_threshold_check/sim_scan/$SC.par$PAR.seed$SEED
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3; NP=/gnu/store/303jzcxkzci4nnlb9slmh9jcxnr7mdgs-python-numpy-1.26.2/lib/python3.11/site-packages
WF=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1); ST=$(ls -d /gnu/store/*samtools-1.19*/bin/samtools | head -1)
log () { echo "[$(date '+%F %T %Z')] $*"; }
[ ! -e $OUT ] || { log "ERROR $OUT exists, never overwrite"; exit 1; }
W=/scratch/guarracino/tmp/final33_reruns/simscan.$SLURM_ARRAY_JOB_ID.$SLURM_ARRAY_TASK_ID; mkdir -p $W/paf $W/scan $W/out
trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "host $(hostname), task $SLURM_ARRAY_TASK_ID, scenario $SC, paralog divergence $PAR, seed $SEED, pairs $PAIRS, haplotypes per arm $N, $($WF --version 2>&1 | head -1), wfmash -p 95 -F 0.01, scripts md5 $(md5sum $R/scripts/sim_duplication_null.py /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/conv_threshold_check/conversion_scan.py | cut -c1-32 | tr '\n' ' ')"
PYTHONPATH=$NP $PY $R/scripts/sim_duplication_null.py --scenario $SC --seed $SEED --pairs $PAIRS --n $N --paralog $PAR > $W/s.fa 2> $W/out/sim.log
log "simulated: md5 $(md5sum < $W/s.fa | cut -c1-32), $(tail -1 $W/out/sim.log)"
$ST faidx $W/s.fa; n=$(wc -l < $W/s.fa.fai); log "$n sequences, $(awk '{s += $2} END {print s}' $W/s.fa.fai) bp"
export WF BGZ W PY R
cut -f1 $W/s.fa.fai | xargs -P 12 -I{} bash -c 'set -euo pipefail; o=$(echo "{}" | tr ":@#-" "____"); $WF -p 95 -F 0.01 --target-prefix "{}" -t 4 $W/s.fa --quiet 2> $W/paf/$o.err | $BGZ > $W/paf/$o.paf.gz'
m=$(ls $W/paf/*.paf.gz | wc -l); [ $m -eq $n ] || { log "ERROR $m PAFs for $n targets"; exit 1; }
log "wfmash done: $m PAFs, $(zcat $W/paf/*.paf.gz | wc -l) records"
ls $W/paf/*.paf.gz > $W/pafs.list
seq 1 40 | xargs -P 40 -I{} bash -c 'set -euo pipefail; $PY /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/conv_threshold_check/conversion_scan.py --list $W/pafs.list --chunk {}/40 --out $W/scan/c{} 2> $W/scan/c{}.log'
for k in bins tracts; do (head -1 $W/scan/c1.$k.tsv; for c in $(seq 1 40); do tail -n +2 $W/scan/c$c.$k.tsv; done) | xz -T 8 > $W/out/$k.tsv.xz; done
cat $W/scan/c*.log | xz > $W/out/scan.log.xz
log "scan done: $(xzcat $W/out/bins.tsv.xz | awk -F'\t' 'NR > 1 {n++; s += $7; c += $NF} END {print n " bins, " s " scored, " c " converted"}'), $(( $(xzcat $W/out/tracts.tsv.xz | wc -l) - 1 )) tracts"
cmp <(xzcat $W/out/bins.tsv.xz | cut -f1-12) <(xzcat $OLD/bins.tsv.xz | cut -f1-12); log "columns 1-12 identical to the published simulation"
paste <(xzcat $OLD/bins.tsv.xz | cut -f13) <(xzcat $W/out/bins.tsv.xz | cut -f13) | awk 'NR > 1 && $1 != $2 {n[$1 ">" $2]++} END {for (k in n) print "CHANGED", k, n[k]}'
if false; then tar cf $W/out/paf.tar -C $W paf; log "kept the PAFs of seed 1: $(du -h $W/out/paf.tar | cut -f1)"; fi
mkdir -p $OUT.part && cp $W/out/* $OUT.part/ && mv $OUT.part $OUT
log "done: $(ls $OUT | tr '\n' ' ')"
