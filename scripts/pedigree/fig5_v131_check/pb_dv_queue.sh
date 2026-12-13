#!/bin/bash
# Parabricks deepvariant worker: takes the next unclaimed "SM H SRC" line of LIST (claims in LIST.claimed under flock, shared by several workers)
# and runs pb_dv.sh on GPU with CORES; before each job waits until the GPU has >= 40,000 MiB free.
# usage: bash pb_dv_queue.sh LIST GPU CORES
set -euo pipefail
I=${ILL:-illumina}; A=${ASM:-norm_v131}; LP=${LOGP:-}  # v1.3.2 re-alignment: ILL=illumina_v132 ASM=v132_work/norm LOGP=v132.
free () { [ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $1) -ge 40000 ]; }
claim () { ( flock 9; while read -r sm h src; do grep -qx "$sm $h $src" $1.claimed || { echo "$sm $h $src" >> $1.claimed; echo "$sm $h $src"; break; }; done < $1 ) 9>> $1.lock; }
touch $1.claimed
while true; do
  until free $2; do echo "[$(date -Is)] GPU $2 busy, waiting"; sleep 300; done
  j=$(claim $1); [ -n "$j" ] || break; read -r sm h src <<< "$j"
  echo "[$(date -Is)] GPU $2 cores $3: $sm $h $src"; bash scripts_tmp/pb_dv.sh $sm $h $src $2 $3 > logs/${LP}pbdv.$sm.$h.$src.log 2>&1 || { echo "[$(date -Is)] ERROR $sm $h $src, see logs/${LP}pbdv.$sm.$h.$src.log"; exit 1; }
  grep -E "^\[.*(wall|records|DONE)" logs/${LP}pbdv.$sm.$h.$src.log
done; echo "[$(date -Is)] GPU $2: nothing left, DONE"
