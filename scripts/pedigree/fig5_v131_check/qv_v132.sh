#!/bin/bash
# Merqury QV before/after the short-read corrections (v1.3.2 step 5), same pipeline as merqury_run.sbatch, on lambda01.
# Waits for apply_edits.py DONE on all 8 haplotypes; inputs v132_work/short/HAP.v131.own.fa (before) and HAP.fa (after), bgzipped into
# v132_work/qv_in/{pre,short}/HAP.fa.gz; out merqury/v132pre/SM and merqury/v132short/SM. usage: qv_v132.sh CORES PARALLEL THREADS
set -euxo pipefail
C=$1; P=$2; T=$3; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
for h in PAN010#1 PAN010#2 PAN011#1 PAN011#2 PAN027#1 PAN027#2 PAN028#1 PAN028#2; do
  until grep -q "DONE $h\$" logs/apply_edits.$h.log 2>/dev/null; do grep -qE "ERROR|Traceback" logs/apply_edits.$h.log 2>/dev/null && { echo "ERROR apply_edits $h failed"; exit 1; }; sleep 60; done; done
echo "[$(date -Is)] all 8 haplotypes corrected"
mkdir -p v132_work/qv_in/pre v132_work/qv_in/short
for h in PAN010#1 PAN010#2 PAN011#1 PAN011#2 PAN027#1 PAN027#2 PAN028#1 PAN028#2; do
  /usr/bin/bgzip -@ 4 -c v132_work/short/$h.v131.own.fa > v132_work/qv_in/pre/$h.fa.gz
  /usr/bin/bgzip -@ 4 -c v132_work/short/$h.fa > v132_work/qv_in/short/$h.fa.gz; done
echo "[$(date -Is)] inputs written"
export SLURM_CPUS_PER_TASK=$T
for s in PAN010 PAN011 PAN027 PAN028; do for t in pre short; do echo "$s $t"; done; done | \
  xargs -P $P -L 1 sh -c 'taskset -c '"$C"' bash scripts_tmp/merqury_run.sbatch '"$D"' $0 v132_work/qv_in/$1 v132$1 > logs/qv_v132.$0.$1.log 2>&1 || { echo FAILED $0 $1; exit 1; }'
for t in pre short; do for s in PAN010 PAN011 PAN027 PAN028; do echo "v132$t $(cat merqury/v132$t/$s/$s.qv | tr '\n' ' ')"; done; done
echo "[$(date -Is)] DONE"
