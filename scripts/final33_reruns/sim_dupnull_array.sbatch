#!/bin/bash
#SBATCH -J rs_simfull
#SBATCH -c 32
#SBATCH --mem=64G
#SBATCH -t 04:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus06,octopus07
# Chromosome ends after one duplication without exchange (sim_duplication_null.py, 20 pairs of arms, 20 haplotypes each, 300 kb), aligned
# with the parameters of the final alignments (wfmash -p 95 -F 0.01, one run per target), and counted with the program and the bins of the
# real data (divergence_by_distance_per_base.py, 2 kb bins to 50 kb, coarser beyond). Unrelated pairs share no sequence, so the queries of
# a target are the 40 copies of its own pair of arms (five replicates gave the same tables as the alignments of all 800 copies).
# Array task: seed = (task-1)/6+1, divergence away from the telomere = 2, 3.5, 4.5, 6, 8 or 10%. SCENARIOS: uniform and tipmu have no exchange, tipexchange (complete exchange in the first 20 kb) is the positive control.
# usage: sbatch --array=1-300%N -o LOGDIR/%x.%a.%A.log sim_dupnull_array.sbatch OUTDIR SCRIPTDIR THETA "SCENARIOS"   (THETA = divergence between two copies of one arm: 0.0015 with --array=1-300, 0.001, 0.003 and 0.0045 with 1-60, all "uniform tipmu", and 0.0015 with 1-6 and tipexchange)
set -euxo pipefail
OUT=$1; S=$2; TH=$3; SCS=$4; i=$((SLURM_ARRAY_TASK_ID - 1)); SEED=$((i / 6 + 1)); D=(0.02 0.035 0.045 0.06 0.08 0.10); PD=${D[$((i % 6))]}; T=$SLURM_CPUS_PER_TASK
R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3; NP=/gnu/store/303jzcxkzci4nnlb9slmh9jcxnr7mdgs-python-numpy-1.26.2/lib/python3.11/site-packages
export WF=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1); export BGZ; ST=$(ls -d /gnu/store/*samtools-1.19*/bin/samtools | head -1)
log () { echo "[$(date '+%F %T %Z')] $*"; }
O=$OUT/p$PD.seed$SEED.tsv; [ ! -e $O ] || { log "ERROR $O exists"; exit 1; }
export W=/scratch/guarracino/tmp/phrs/simfull.$SLURM_ARRAY_JOB_ID.$SLURM_ARRAY_TASK_ID; mkdir -p $W; trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "host $(hostname) seed $SEED divergence $PD theta $TH, $($WF --version 2>&1 | head -1)"; md5sum $S/*.py; A=""
one () { # SCENARIO DIVERGENCE
  local d=$W/$1.p$2; mkdir -p $d/paf $d/fa; log "$1 $2"
  PYTHONPATH=$NP $PY $S/sim_duplication_null.py --scenario $1 --seed $SEED --pairs 20 --theta $TH --paralog $2 --profile $R/sim_dupnull/in/allelic_alignability.tsv.xz > $d/s.fa 2> $d/sim.log
  awk -v d=$d/fa '/^>/ {match($0, /_chr[0-9]+_/); n = substr($0, RSTART + 4, RLENGTH - 5); f = d "/" int((n + 1) / 2) ".fa"} {print > f}' $d/s.fa
  for f in $d/fa/*.fa; do $ST faidx $f; done
  grep -h '>' $d/s.fa | tr -d '>' > $d/keep.txt; [ $(wc -l < $d/keep.txt) = 800 ]
  for f in $d/fa/*.fa; do cut -f1 $f.fai | awk -v f=$f -v d=$d '{print f, $1, d}'; done | xargs -P $T -L 1 bash -c 'set -euo pipefail; o=$(echo "$1" | tr ":@#-" "____"); $WF -p 95 -F 0.01 --target-prefix "$1" -t 1 $0 --quiet 2> $2/paf/$o.err | $BGZ > $2/paf/$o.paf.gz'
  [ $(ls $d/paf/*.paf.gz | wc -l) = 800 ]; printf "" | $BGZ > $d/nomask.tsv.gz
  $PY $S/divergence_by_distance_per_base.py --pafdir $d/paf --mask $d/nomask.tsv.gz --keep $d/keep.txt --workers $T --out $d/t.tsv 2> $d/t.log; log "aligned and counted: $(zcat $d/paf/*.paf.gz | wc -l) records, $(tail -1 $d/t.log)"
  rm -r $d/paf $d/fa $d/s.fa; A="$A $1.p$2.seed$SEED=$d/t.tsv"
}
for s in $SCS; do one $s $PD; done
$PY $S/sim_null_arm_pairs.py $A > $W/seed.tsv; mkdir -p $OUT; cp $W/seed.tsv $O; log "done $(wc -l < $O) rows"
