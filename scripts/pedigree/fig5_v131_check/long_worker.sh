#!/bin/bash
# Long-read worker: take the next unclaimed "SM GROUP" line of LIST (claims in LIST.claimed under flock, shared by several workers)
# and run long_map.sh with winnowmap -t THREADS pinned to CORES. AFTER_GPU = yes: start only when every line of the short-read GPU
# list is claimed and no short_gpu.sh job runs (its cores are then free). usage: [LOGP=PREFIX] bash long_worker.sh LIST THREADS CORES AFTER_GPU   (LREF, LMAP pass through to long_map.sh)
set -euo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; L=$1; T=$2; C=$3; Q=scripts_tmp/short_gpu_queue_1.txt
claim () { ( flock 9; while read -r sm g; do grep -qx "$sm $g" $L.claimed || { echo "$sm $g" >> $L.claimed; echo "$sm $g"; break; }; done < $L ) 9>> $L.lock; }
if [ $4 = yes ]; then
  until [ $(sort -u $Q.claimed | wc -l) -ge $(sort -u $Q | wc -l) ] && ! pgrep -u $USER -f "bash scripts_tmp/short_gpu.sh" > /dev/null; do
    echo "[$(date -Is)] short-read GPU jobs still running, waiting"; sleep 300; done
fi
touch $L.claimed
while true; do
  j=$(claim); [ -n "$j" ] || break; sm=${j% *}; g=${j#* }
  echo "[$(date -Is)] cores $C: $sm $g"; bash scripts_tmp/long_map.sh $sm $g $T $C > logs/${LOGP:-}longmap.$sm.$g.log 2>&1 || { echo "[$(date -Is)] ERROR $sm $g, see logs/${LOGP:-}longmap.$sm.$g.log"; exit 1; }
  grep -E "^\[.*DONE" logs/${LOGP:-}longmap.$sm.$g.log
done; echo "[$(date -Is)] cores $C: nothing left, DONE"
