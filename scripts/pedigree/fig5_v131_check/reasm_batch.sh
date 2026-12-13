#!/bin/bash
# Run reasm_local.sh (UL=1) one after the other on the candidate list (plan step 7, test only: nothing applied).
# list = reasm_candidates.py output (v1.3.2 coordinates) minus IG/TR/HLA mask regions, error_kmers >= MIN; converted to v1.3.1
# coordinates (reasm_local.sh reads longmap/ on longref/ = v1.3.1) with v132_work/full/HAP.chain (target v1.3.1, query v1.3.2). usage: reasm_batch.sh CANDIDATES_TSV MIN PAD CORES
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; L=$1; MIN=$2; P=$3; C=$4
log(){ echo "[$(date -Is)] $*"; }
python3 scripts_tmp/reasm_list.py $L $MIN inf > v132_work/reasm/batch2.list
log "$(wc -l < v132_work/reasm/batch2.list) regions (error k-mers >= $MIN, outside IG/TR/HLA), pad $P, cores $C"
while read -r h ch s e s2 e2; do
  log "region $h $ch v1.3.1 $s-$e (v1.3.2 $s2-$e2)"
  UL=1 bash scripts_tmp/reasm_local.sh "$h" $ch $s $e $P $C > "logs/reasm.${h/\#/_}.$ch.$s.ul.log" 2>&1 && log "DONE region $h $ch $s" || log "FAILED region $h $ch $s (see logs/reasm.${h/\#/_}.$ch.$s.ul.log)"
done < v132_work/reasm/batch2.list
log "ALL DONE"
