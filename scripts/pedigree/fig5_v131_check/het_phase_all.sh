#!/bin/bash
# Run het_phase.py per chromosome in parallel and merge. usage: het_phase_all.sh CORES PARALLEL CHILD_HAP PARENT_H1 PARENT_H2
set -euxo pipefail
CORES=$1; P=$2; K=$3; P1=$4; P2=$5
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; O=illumina/concord/$K.het; T=illumina/concord/het_parts/$K; mkdir -p $T
echo "[$(date -u +%FT%T)] start $K parents $P1 $P2 cores $CORES parallel $P"
cut -f1 illumina/ref/$K.decoy.fa.fai | grep "^$K#chr" | sed "s/^$K#//" > $T/chroms.txt
echo "[$(date -u +%FT%T)] $(wc -l < $T/chroms.txt) chromosomes"
xargs -P $P -I{} sh -c "taskset -c $CORES nice -n 10 python3 scripts_tmp/het_phase.py '$K' '$P1' '$P2' $S $T/{} {} > $T/{}.log 2>&1 || { echo FAILED {}; exit 1; }" < $T/chroms.txt
n=0; while read c; do test -s $T/$c.tsv || { echo "ERROR missing $T/$c.tsv"; exit 1; }; n=$((n+1)); done < $T/chroms.txt
{ head -1 $T/chr1.tsv; while read c; do tail -n +2 $T/$c.tsv; done < $T/chroms.txt; } > $O.tsv
{ printf "decision\tcalls\n"; tail -n +2 $O.tsv | cut -f9 | sort | uniq -c | sort -k1,1nr | awk '{print $2"\t"$1}'; } > $O.summary.tsv
echo "[$(date -u +%FT%T)] merged $n chromosomes, $(($(wc -l < $O.tsv)-1)) rows"; cat $O.summary.tsv
echo "[$(date -u +%FT%T)] DONE $K"
