#!/bin/bash
# Every 10 min check the alignment workers on lambda01; exit (so the caller is told) at the first ERROR line in a worker, job or
# post-processing log, when a worker process is gone without its final DONE, or when all four workers have printed DONE.
# usage: bash watch_alignments.sh
set -uo pipefail
cd /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131
W="logs/shortgpu_worker_02.log logs/shortgpu_worker_3.log logs/long_worker_96-191.log logs/long_worker_64-95_192-255.log"
while true; do
  e=$(grep -H -E "^(\[[^]]*\] )?ERROR" $W logs/shortgpu.*.log logs/shortpost.*.log logs/longmap.*.log 2>/dev/null | grep -v -E "\.(oom|failed_[a-z0-9]+|first)\.log:")
  [ -n "$e" ] && { echo "[$(date -Is)] ERROR found:"; echo "$e" | cut -c1-250; exit 1; }
  n=0; for f in $W; do grep -q -E "(nothing left|queue), DONE|nothing left, DONE" $f && n=$((n + 1)); done
  [ $n -eq 4 ] && { echo "[$(date -Is)] all 4 workers DONE"; exit 0; }
  a=$(pgrep -u $USER -f -c "short_gpu_queue.sh|long_worker.sh|short_gpu.sh|long_map.sh")
  [ $a -eq 0 ] && { echo "[$(date -Is)] no worker process left but only $n of 4 workers DONE"; exit 1; }
  sleep 600
done
