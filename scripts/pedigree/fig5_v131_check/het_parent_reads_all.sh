#!/bin/bash
# Run het_parent_reads.py on each child haplotype once its het_phase_all.sh run is DONE. usage: het_parent_reads_all.sh CORES
set -euxo pipefail
CORES=$1
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
for t in "PAN027#1 PAN010#1 PAN010#2" "PAN027#2 PAN011#1 PAN011#2" "PAN028#1 PAN027#1 PAN027#2" "PAN028#2 PAN027#1 PAN027#2"; do
  set -- $t
  until grep -v '^+' logs/het_phase_all.log | grep -q "DONE $1\$"; do
    pgrep -u "$USER" -f "bash scripts_tmp/het_phase_all" > /dev/null || { echo "ERROR het_phase_all ended without DONE $1"; exit 1; }; sleep 60; done
  echo "[$(date -u +%FT%T)] start $1"
  taskset -c $CORES nice -n 10 python3 scripts_tmp/het_parent_reads.py "$1" "$2" "$3" $S "illumina/concord/$1.het_parent_reads"
  echo "[$(date -u +%FT%T)] DONE $1"
done
