#!/bin/bash
#SBATCH -J rs_simarms
#SBATCH -c 48
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -p allnodes,tux
#SBATCH --exclude=octopus02,octopus05,octopus07,tux05
#SBATCH -N 1
# False calls of the conversion scan on ends simulated without exchange (conversion_scan.py, 2 kb bins), over the divergence between copies of one arm that the converted bins of the data have.
# One group of 20 arms (every arm has 19 others, the bins of the data have up to 23) with 40 haplotypes each, 150 kb, uniform rate, the arms separate right before the oldest ancestor of the copies of one arm.
# Task 1-25: allelic divergence (theta) 0.15, 0.3, 0.5, 1, 2%, setting = (task-1)/5, seed = (task-1)%5+1. usage: sbatch --array=1-25%8 sim_scan_array.sbatch
set -euxo pipefail
THS=(0.0015 0.003 0.005 0.01 0.02); i=$((SLURM_ARRAY_TASK_ID - 1)); k=$((i / 5)); SC=uniform; TH=${THS[$k]}; SEED=$((i % 5 + 1)); PAR=$TH; N=40
R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; H=$R/conv_threshold_check; D=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/certain/review/no11; OUT=$D/simarms/$SC.theta$TH.par$PAR.seed$SEED
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3; NP=/gnu/store/303jzcxkzci4nnlb9slmh9jcxnr7mdgs-python-numpy-1.26.2/lib/python3.11/site-packages
WF=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1); ST=$(ls -d /gnu/store/*samtools-1.19*/bin/samtools | head -1)
log () { echo "[$(date '+%F %T %Z')] $*"; }
[ ! -e $OUT ] || { log "ERROR $OUT exists, never overwrite"; exit 1; }
W=/scratch/guarracino/tmp/phrs/simarms.$SLURM_JOB_ID; mkdir -p $W/paf $W/scan $W/out; trap 'rc=$?; rm -r $W; echo "exit status $rc"' EXIT
log "host $(hostname), task $SLURM_ARRAY_TASK_ID, scenario $SC, theta $TH, paralog $PAR, seed $SEED, scripts md5 $(md5sum $D/sim_duplication_null.py $H/conversion_scan.py | cut -c1-32 | tr '\n' ' ')"
PYTHONPATH=$NP $PY $D/sim_duplication_null.py --scenario $SC --seed $SEED --pairs 1 --arms 20 --length 150000 --n $N --theta $TH --paralog $PAR > $W/s.fa 2> $W/out/sim.log; cat $W/out/sim.log
$ST faidx $W/s.fa; n=$(wc -l < $W/s.fa.fai); export WF BGZ W PY H
cut -f1 $W/s.fa.fai | xargs -P 12 -I{} bash -c 'set -euo pipefail; o=$(echo "{}" | tr ":@#-" "____"); $WF -p 95 -F 0.01 --target-prefix "{}" -t 4 $W/s.fa --quiet 2> $W/paf/$o.err | $BGZ > $W/paf/$o.paf.gz'
m=$(ls $W/paf/*.paf.gz | wc -l); [ $m -eq $n ] || { log "ERROR $m PAFs for $n targets"; exit 1; }
log "wfmash done: $m PAFs"; ls $W/paf/*.paf.gz > $W/pafs.list
seq 1 40 | xargs -P 40 -I{} bash -c 'set -euo pipefail; $PY $H/conversion_scan.py --list $W/pafs.list --chunk {}/40 --out $W/scan/c{} 2> $W/scan/c{}.log'
for t in bins tracts; do (head -1 $W/scan/c1.$t.tsv; for c in $(seq 1 40); do tail -n +2 $W/scan/c$c.$t.tsv; done) | xz -T 8 > $W/out/$t.tsv.xz; done
mkdir -p $D/simarms $OUT.part; cp $W/out/* $OUT.part/; mv $OUT.part $OUT; log "done"
