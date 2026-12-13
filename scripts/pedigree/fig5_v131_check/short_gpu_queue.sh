#!/bin/bash
# GPU worker: take the next unclaimed "SM SOURCE" line of LIST (claims in LIST.claimed, under flock, so several workers share one list)
# and run short_gpu.sh on its GPUs; before each job wait until its GPUs have >= 42,000 MiB free (fq2bam uses ~38,300).
# usage: bash short_gpu_queue.sh LIST GPU_HAP1 GPU_HAP2   (GPU_HAP1 = GPU_HAP2: one-GPU worker, haplotypes one after the other)
set -euo pipefail
I=${ILL:-illumina}; A=${ASM:-norm_v131}; LP=${LOGP:-}  # v1.3.2 re-alignment: ILL=illumina_v132 ASM=v132_work/norm LOGP=v132.
free () { for g in $1 $2; do [ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $g) -ge 42000 ] || return 1; done; }  # GPUs may be shared with small processes of other users
claim () { ( flock 9; while read -r sm src; do grep -qx "$sm $src" $1.claimed || { echo "$sm $src" >> $1.claimed; echo "$sm $src"; break; }; done < $1 ) 9>> $1.lock; }
touch $1.claimed
while true; do
  until free $2 $3; do echo "[$(date -Is)] GPU $2 or $3 busy, waiting"; sleep 300; done
  j=$(claim $1); [ -n "$j" ] || break; sm=${j% *}; src=${j#* }
  echo "[$(date -Is)] GPUs $2 $3: $sm $src"; bash scripts_tmp/short_gpu.sh $sm $src $2 $3 > logs/${LP}shortgpu.$sm.$src.log 2>&1 || { echo "[$(date -Is)] ERROR $sm $src, see logs/${LP}shortgpu.$sm.$src.log"; exit 1; }
  grep -E "^\[.*DONE" logs/${LP}shortgpu.$sm.$src.log
done; echo "[$(date -Is)] GPUs $2 $3: nothing left, DONE"
