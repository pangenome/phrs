#!/bin/bash
# One local-reassembly round from list to checked candidates, applying nothing (user 2026-12-12: also the regions with < 1,000 error k-mers).
# 1 reasm_list.py: regions of v132_work/reasm/candidates.tsv outside IG/TR/HLA with MIN <= error k-mers < MAX, minus EXCLUDE lists
# 2 WORKERS reasm_worker.sh (reasm_local.sh UL=1: hifiasm --ul + flye on the region's HiFi and ONT reads), CPW cores each from FIRST
# 3 reasm_review.py: spanning contigs and the rules (chromosome end or satellite: hifiasm and flye must agree, inner: no disagreeing assembler)
# 4 per candidate: reasm_reads.py v132 (reads on the whole old vs new v1.3.2 genome: MAPQ, differences per kb, Illumina k-mers) and
#   reasm_relatives.py (relatives along the lines of descent must not carry the old sequence better)
# Pieces that pass are added to v132_work/reasm/accepted.tsv only with the user, then run_v132.sh from step 5.
# env SLURM_N (default 0): that many unclaimed regions go to an array on the octopus/tux cluster (reasm_slurm.sbatch, partition
#   SLURM_PART, default tux, at most SLURM_MAX at once, default 20), claimed in LIST.claimed so lambda01 workers skip them.
# env FROM=2: the list exists (a running round): start workers W0.. and the cluster part only. Step 2 ends when every lambda01 worker log
#   of the round says 'nothing left' and the cluster array has left the queue; then steps 3-4.
# usage: reasm_round.sh NAME MIN MAX PAD WORKERS CPW FIRST [EXCLUDE_LIST ...]   out: v132_work/reasm/NAME.{list,review.tsv,review.tsv.dirs/}
# FROM=3: only steps 3-4.
# env W0 (default 0): index of the first lambda01 worker started now (cores FIRST + i * CPW; old workers keep their own cores).
set -euxo pipefail
N=$1; MIN=$2; MAX=$3; P=$4; WK=$5; CPW=$6; F=$7; shift 7; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
R=v132_work/reasm; L=$R/$N.list; log(){ echo "[$(date -Is)] $*"; }
declare -A REL=([PAN010]="PAN027 PAN028" [PAN011]="PAN027 PAN028" [PAN027]="PAN010 PAN011 PAN028" [PAN028]="PAN027 PAN010 PAN011")
log "start $N: error k-mers $MIN to $MAX, pad $P, $WK workers x $CPW cores from core $F, exclude: $*"
if [ ${FROM:-1} = 1 ]; then
  [ -e $L ] && { log "ERROR $L exists (a round of this name ran before)"; exit 1; }
  python3 scripts_tmp/reasm_list.py $R/candidates.tsv $MIN $MAX "$@" > $L
  log "step 1: $(wc -l < $L) regions in $L"
fi
if [ ${FROM:-1} -le 2 ]; then
  touch $L.claimed; SN=${SLURM_N:-0}; J=""
  if [ $SN -gt 0 ]; then
    ( flock 9; awk -v k=$SN 'FILENAME == ARGV[1] {c[$0]; next} !($0 in c) && n < k {print; n++}' $L.claimed $L > $R/$N.slurm.list; cat $R/$N.slurm.list >> $L.claimed ) 9>> $L.lock
    n=$(wc -l < $R/$N.slurm.list); J=$(ssh octopus01 "cd $D && sbatch --parsable --array=1-$n%${SLURM_MAX:-20} -p ${SLURM_PART:-tux} -J reasm_$N -o logs/reasm_round.$N.wslurm.%a.log scripts_tmp/reasm_slurm.sbatch $R/$N.slurm.list $P")
    log "step 2: $n regions to the cluster ($R/$N.slurm.list), job $J, partition ${SLURM_PART:-tux}"
  fi
  for i in $(seq ${W0:-0} $((WK - 1))); do a=$((F + i * CPW)); nohup bash scripts_tmp/reasm_worker.sh $L $P $a-$((a + CPW - 1)) > logs/reasm_round.$N.w$i.log 2>&1 < /dev/null & done
  log "step 2: lambda01 workers $(ls logs/reasm_round.$N.w[0-9]*.log | wc -l) (started now: ${W0:-0} to $((WK - 1)))"
  while true; do
    left=0; for w in logs/reasm_round.$N.w[0-9]*.log; do grep -q "nothing left, DONE" $w || left=$((left + 1)); done
    q=$(ssh octopus01 "squeue -h -u \$USER -n reasm_$N | wc -l")  # also an array of an earlier start of this round
    [ $left = 0 ] && [ $q = 0 ] && break; sleep 300
  done
  [ -n "$J" ] && log "cluster job $J: $(ssh octopus01 "sacct -n -X -j $J -o State" | sort | uniq -c | tr -s ' ' | tr '\n' ';')"
fi
log "step 2 done: $(cat logs/reasm_round.$N.w*.log | grep -c '^\[.*\] DONE region') regions DONE, $(cat logs/reasm_round.$N.w*.log | grep -c '^\[.*\] FAILED region') FAILED"
python3 scripts_tmp/reasm_review.py $L $P $R/$N.review.tsv
log "step 3: decisions $(awk -F'\t' 'NR > 1 {print $NF}' $R/$N.review.tsv | sort | uniq -c | tr -s ' ' | tr '\n' ';')"
# step 4 runs 4 candidates at a time, each on its own quarter of the cores (minimap2 indexing of the two genomes is the slow part)
check(){ d=$1; i=$2; q=$((WK * CPW / 4)); a=$((F + i % 4 * q)); sm=$(basename $d | cut -d'#' -f1)
  log "step 4: $d ($sm, relatives ${REL[$sm]}) cores $a-$((a + q - 1))"
  taskset -c $a-$((a + q - 1)) python3 scripts_tmp/reasm_reads.py $d $a-$((a + q - 1)) $sm v132 > $d/reasm_reads.log 2>&1 || { log "ERROR reasm_reads $d"; tail -5 $d/reasm_reads.log; return 1; }
  taskset -c $a-$((a + q - 1)) python3 scripts_tmp/reasm_relatives.py $d $a-$((a + q - 1)) ${REL[$sm]} > $d/reasm_relatives.log 2>&1 || { log "ERROR reasm_relatives $d"; tail -5 $d/reasm_relatives.log; return 1; }
  log "step 4 done: $d"; }
i=0; pids=(); bad=0
for d in $(ls -d $R/$N.review.tsv.dirs/* 2>/dev/null); do
  check $d $i & pids+=($!); i=$((i + 1))
  if [ ${#pids[@]} = 4 ]; then for p in ${pids[@]}; do wait $p || bad=$((bad + 1)); done; pids=(); fi
done
for p in ${pids[@]}; do wait $p || bad=$((bad + 1)); done
[ $bad = 0 ] || { log "ERROR $bad candidate checks failed (see their reasm_reads.log / reasm_relatives.log)"; exit 1; }
log "DONE $N: $(ls -d $R/$N.review.tsv.dirs/* 2>/dev/null | wc -l) candidates checked; results in $R/$N.review.tsv.dirs/*/{reads.v132.tsv,relatives.tsv}"
