#!/bin/bash
# Speed test (short_bench.sh), then short_map.sh for a list of "SM H SOURCE" one after the other at THREADS threads; before each step
# wait while lambda01 has fewer than MINIDLE idle cores (from /proc/stat over 10 s; the load average misleads: winnowmap runs 194 threads
# pinned to 64 cores). usage: bash short_queue.sh LIST THREADS MINIDLE
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
idle () { read -r _ a b c d e f g _ < /proc/stat; sleep 10; read -r _ A B C D E F G _ < /proc/stat; echo $(( 256 * (D - d) / ((A + B + C + D + E + F + G) - (a + b + c + d + e + f + g)) )); }
gate () { while [ $(idle) -lt $1 ]; do echo "[$(date -Is)] idle cores < $1, waiting"; sleep 300; done; }
gate $3; echo "[$(date -Is)] speed test"; bash scripts_tmp/short_bench.sh > logs/short_bench.log 2>&1; grep -E "pairs|Real time|element R1" logs/short_bench.log
while read -r sm h src; do
  gate $3; echo "[$(date -Is)] queue: $sm $h $src"
  bash scripts_tmp/short_map.sh $sm $h $src $2 > logs/shortmap.$sm.$h.$src.log 2>&1 || { echo "[$(date -Is)] ERROR $sm $h $src, see logs/shortmap.$sm.$h.$src.log"; exit 1; }
  echo "[$(date -Is)] queue: $sm $h $src done"; done < $1
echo "[$(date -Is)] queue DONE"
