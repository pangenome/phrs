#!/bin/bash
#SBATCH -J kallctl
#SBATCH -p allnodes
#SBATCH -c 1
#SBATCH --mem=48G
#SBATCH -t 2-00:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%j.log
# Rounds of the all-vs-all mash PHR call at 500 kb (kmerall_next.py, kmerall_chunk.sbatch with sbatch --wait) until no window is needed;
# then the combined table and kmer_phr_call.py with the paper rule (>= 2 chromosomes with >= 5 flanks, stop 4).
# Set version (2026-12-09): FAI, PAPER (call to compare with) and PARTS (target sketches) from env; chunks run kmerall_chunk_set.sbatch.
# usage: FAI=... PAPER=... PARTS=... sbatch --export=ALL kmerall_controller_set.sbatch RDIR CHUNK_WINDOWS PARTS THROTTLE
set -euxo pipefail
RD=$1; N=$2; P=$3; T=$4; D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; S=$D/scripts
echo "FAI $FAI PAPER $PAPER PARTS $PARTS"; [ -s $FAI ] && [ -s $PAPER ] && [ -d $PARTS ]; export PARTS
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
log () { echo "[$(date -Is)] $*"; }
mkdir -p $RD; log "rdir $RD, chunk $N windows, $P target parts, throttle $T"
for p in $(seq 1 $P); do [ -s $PARTS/part_$p.msh ] || { log "ERROR missing target part $p"; exit 1; }; done
r=1
while :; do
  n=$($PY $S/kmerall_next.py $FAI $D/k500/call/all.tsv $RD $r $P 5)
  log "round $r: $n windows"
  [ "$n" -eq 0 ] && break
  tasks=$(( ( (n + N - 1) / N ) * P ))
  sbatch --wait --array=1-$tasks%$T --exclude=octopus05,octopus06,octopus07 --export=ALL $D/kmerall_chunk_set.sbatch $RD $r $N $P
  got=$(ls $RD/r$r/out/ | grep -c '^q.*_p.*\.tsv$')
  [ "$got" -eq "$tasks" ] || { log "ERROR round $r: $got of $tasks outputs"; exit 1; }
  log "round $r done: $tasks tasks"; r=$((r + 1))
done
$PY $S/kmerall_next.py $FAI $D/k500/call/all.tsv $RD 0 $P 5
$PY $D/kmer_phr_call.py $FAI $PAPER $RD/call 0.05 4 paper5 $RD/combined.ref.tsv
log "done"
