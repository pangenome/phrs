#!/bin/bash
# multi_allelic.py on all 8 haplotypes, per chromosome in parallel, then merge. usage: multi_all.sh CORES PARALLEL
set -euxo pipefail
CORES=$1; P=$2; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
for t in "PAN010#1 PAN010#2" "PAN010#2 PAN010#1" "PAN011#1 PAN011#2" "PAN011#2 PAN011#1" "PAN027#1 PAN027#2" "PAN027#2 PAN027#1" "PAN028#1 PAN028#2" "PAN028#2 PAN028#1"; do
  set -- $t; H=$1; OH=$2; T=illumina/concord/multi_parts/$H; O=illumina/concord/$H.multi; mkdir -p $T
  echo "[$(date -u +%FT%T)] start $H sister $OH"
  cut -f1 illumina/ref/$H.decoy.fa.fai | grep "^$H#chr" | sed "s/^$H#//" > $T/chroms.txt
  xargs -P $P -I{} sh -c "taskset -c $CORES nice -n 10 python3 scripts_tmp/multi_allelic.py '$H' '$OH' $S $T/{} {} > $T/{}.log 2>&1 || { echo FAILED $H {}; exit 1; }" < $T/chroms.txt
  while read c; do test -s $T/$c.tsv || { echo "ERROR missing $T/$c.tsv"; exit 1; }; done < $T/chroms.txt
  { head -1 $T/chr1.tsv; while read c; do tail -n +2 $T/$c.tsv; done < $T/chroms.txt; } > $O.tsv
  { printf "decision\tcalls\n"; tail -n +2 $O.tsv | cut -f15 | sort | uniq -c | sort -k1,1nr | awk '{print $2"\t"$1}'; } > $O.summary.tsv
  echo "[$(date -u +%FT%T)] merged $H $(($(wc -l < $O.tsv)-1)) rows"; cat $O.summary.tsv
  echo "[$(date -u +%FT%T)] DONE $H"
done
