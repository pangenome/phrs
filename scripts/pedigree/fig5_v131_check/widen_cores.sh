#!/bin/bash
# Every 60 s move my processes pinned to exactly cores 192-255 (started by short_gpu.sh jobs that began before the 96-core change)
# to 64-95,192-255, while any of the given job PIDs is alive. usage: bash widen_cores.sh PID...
set -uo pipefail
while true; do
  for p in $(pgrep -u $USER); do a=$(taskset -cp $p 2>/dev/null | awk '{print $NF}'); [ "$a" = "192-255" ] && taskset -a -cp 64-95,192-255 $p > /dev/null && echo "[$(date -Is)] widened $p $(ps -o comm= -p $p)"; done
  any=0; for p in "$@"; do kill -0 $p 2>/dev/null && any=1; done; [ $any = 1 ] || break; sleep 60
done; echo "[$(date -Is)] jobs $* ended, DONE"
