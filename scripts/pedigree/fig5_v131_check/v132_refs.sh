#!/bin/bash
# v1.3.2 step 6 prep: bgzip + faidx the full builds into v132_work/norm, then 8 make_short_ref.sh (ILL=illumina_v132) in parallel; each must end DONE.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; ST=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
for h in PAN010#1 PAN010#2 PAN011#1 PAN011#2 PAN027#1 PAN027#2 PAN028#1 PAN028#2; do
  /usr/bin/bgzip -@ 8 -c v132_work/full/$h.fa > v132_work/norm/$h.fa.gz; $ST faidx v132_work/norm/$h.fa.gz
  echo "[$(date -Is)] norm $h $(awk '{s += $2} END {print s}' v132_work/norm/$h.fa.gz.fai) bp, full $(awk '{s += $2} END {print s}' v132_work/full/$h.fa.fai) bp"
done
P=""; for s in PAN010 PAN011 PAN027 PAN028; do for n in 1 2; do ILL=illumina_v132 ASM=v132_work/norm taskset -c 0-15 bash scripts_tmp/make_short_ref.sh $s $n > logs/v132.shortref.$s.$n.log 2>&1 & P="$P $!"; done; done
for p in $P; do wait $p; done
for s in PAN010 PAN011 PAN027 PAN028; do for n in 1 2; do grep -q "DONE" logs/v132.shortref.$s.$n.log || { echo "ERROR $s $n"; exit 1; }; done; done
echo "[$(date -Is)] ALL DONE"
