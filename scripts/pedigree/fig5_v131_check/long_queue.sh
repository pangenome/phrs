#!/bin/bash
# Run long_map.sh for a list of "SM GROUP" one after the other at THREADS threads; before each, wait while the lambda01 1-min load
# average is above MAXLOAD (leave room for other users). usage: bash long_queue.sh LIST THREADS MAXLOAD
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
while read -r sm g; do
  while [ $(cut -d. -f1 /proc/loadavg) -gt $3 ]; do echo "[$(date -Is)] load $(cut -d' ' -f1 /proc/loadavg) > $3, waiting"; sleep 300; done
  echo "[$(date -Is)] queue: $sm $g"; bash scripts_tmp/long_map.sh $sm $g $2 > logs/longmap.$sm.$g.log 2>&1 || { echo "[$(date -Is)] ERROR $sm $g, see logs/longmap.$sm.$g.log"; exit 1; }
  echo "[$(date -Is)] queue: $sm $g done"; done < $1
echo "[$(date -Is)] queue DONE"
