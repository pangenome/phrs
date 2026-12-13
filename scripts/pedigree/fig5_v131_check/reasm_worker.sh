#!/bin/bash
# Reassembly worker: claims the next unclaimed line "HAP CHR START END START132 END132" of LIST (flock, LIST.claimed) and runs
# reasm_local.sh (UL=1) on it; several workers share one list. usage: reasm_worker.sh LIST PAD CORES
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; L=$1; P=$2; C=$3; touch $L.claimed
log(){ echo "[$(date -Is)] $*"; }
claim(){ ( flock 9; while read -r l; do grep -qxF "$l" $L.claimed || { echo "$l" >> $L.claimed; echo "$l"; break; }; done < $L ) 9>> $L.lock; }
while true; do
  j=$(claim); [ -n "$j" ] || break; read -r h ch s e s2 e2 <<< "$j"
  log "region $h $ch v1.3.1 $s-$e (v1.3.2 $s2-$e2) cores $C"
  UL=1 bash scripts_tmp/reasm_local.sh "$h" $ch $s $e $P $C > "logs/reasm.${h/\#/_}.$ch.$s.ul.log" 2>&1 && log "DONE region $h $ch $s" || log "FAILED region $h $ch $s (see logs/reasm.${h/\#/_}.$ch.$s.ul.log)"
done
log "nothing left, DONE"
