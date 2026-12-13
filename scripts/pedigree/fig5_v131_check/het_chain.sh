#!/bin/bash
# After multi_all.sh has corrected the parents (DONE PAN027#2 in logs/multi_all.log): het phasing of the 4 children, then the parent read check.
# usage: het_chain.sh
set -euxo pipefail
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
until grep -v '^+' logs/multi_all.log | grep -q "DONE PAN027#2\$"; do
  pgrep -u "$USER" -f "bash scripts_tmp/multi_all.sh" > /dev/null || { echo "ERROR multi_all.sh ended without DONE PAN027#2"; exit 1; }; sleep 60; done
echo "[$(date -u +%FT%T)] parents corrected, start"
for t in "PAN027#1 PAN010#1 PAN010#2" "PAN027#2 PAN011#1 PAN011#2" "PAN028#1 PAN027#1 PAN027#2" "PAN028#2 PAN027#1 PAN027#2"; do
  set -- $t
  bash scripts_tmp/het_phase_all.sh 0-15 16 "$1" "$2" "$3"
  taskset -c 0-15 nice -n 10 python3 scripts_tmp/het_parent_reads.py "$1" "$2" "$3" $S "illumina/concord/$1.het_parent_reads"
  echo "[$(date -u +%FT%T)] CHILD DONE $1"
done
echo "[$(date -u +%FT%T)] ALL DONE"
