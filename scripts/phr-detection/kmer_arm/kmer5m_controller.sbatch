#!/bin/bash
#SBATCH -J kmer5mctl
#SBATCH -p allnodes
#SBATCH -c 1
#SBATCH --mem=24G
#SBATCH -t 2-00:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%j.log
# Rounds of the 5 Mb mash PHR call: kmer5m_next.py lists the windows to compare, kmer5m_chunk.sbatch compares them (sbatch --wait), until no
# window is needed; then kmer5m_next.py ROUND 0 writes the combined table and kmer_phr_call.py calls the PHRs (D 0.05, stop 4, MINREF 1).
# usage: sbatch kmer5m_controller.sbatch RDIR CHUNK_WINDOWS THROTTLE PAPER_TSV
set -euxo pipefail
RD=$1; N=$2; T=$3; PAPER=$4; D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; S=$D/scripts
F5=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/hprcv2.telo_5Mb_trimmed.clean28.fa.gz; MAP=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/hprcv2.telo_5Mb_trimmed.all.names.tsv
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
log () { echo "[$(date -Is)] $*"; }
mkdir -p $RD; log "rdir $RD, chunk $N windows, throttle $T, paper $PAPER"
r=1
while :; do
  n=$($PY $S/kmer5m_next.py $F5.fai $MAP $RD $r 1 $D/k500arms/out/chunk_*.ref.tsv)
  log "round $r: $n windows"
  [ "$n" -eq 0 ] && break
  t=$(( (n + N - 1) / N ))
  sbatch --wait --array=1-$t%$T --exclude=octopus05,octopus06,octopus07 $D/kmer5m_chunk.sbatch $RD $r $N
  got=$(ls $RD/r$r/out/ | grep -c 'ref.tsv$')
  [ "$got" -eq "$t" ] || { log "ERROR round $r: $got of $t chunk outputs"; exit 1; }
  log "round $r done: $t chunks"
  r=$((r + 1))
done
$PY $S/kmer5m_next.py $F5.fai $MAP $RD 0 1 $D/k500arms/out/chunk_*.ref.tsv
$PY $D/kmer_phr_call.py $F5.fai $PAPER $RD/call 0.05 4 1 $RD/combined.ref.tsv
log "done"
