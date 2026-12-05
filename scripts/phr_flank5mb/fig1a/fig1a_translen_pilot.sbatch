#!/bin/bash
#SBATCH -J fig1atl
#SBATCH -p allnodes
#SBATCH -w tux09
#SBATCH -c 16
#SBATCH -t 1-00:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/logs/%x.%j.log
# Is --min-transitive-len 50000 too strict for the Fig. 1A survey? Pilot: the terminal 1 Mb (10 windows of 100 kb, anchored at
# the telomere) of 12 ends (positive controls 13p, Xp, 4q, 10q; ends with sharing 1p, 7p, 5q, 16q; PHR-free 3p, 8q, 2p, 18q)
# queried with --min-transitive-len 5000, 10000, 20000 and 50000, all with -l 3000 and the rest as fig1a_table.sbatch.
# Reports wall time per setting and the partner table per setting (process_paf.sh).
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/fig1a; O=$D/out_tl; mkdir -p $O
IMPG=/scratch/guarracino/tmp/phrs/survold/target/release/impg; IDX=/scratch/guarracino/tmp/phrs/survold/survey.impg; PL=/scratch/guarracino/tmp/phrs/survidx/paf.list
A=/moosefs/guarracino/HPRCv2/coverage/hprc25272-wf/hprcv2.chromAlias.txt
W=/scratch/guarracino/tmp/phrs/fig1a_tl; mkdir -p $W/tmp; export TMPD=$W/tmp
export PATH=/gnu/store/zh9z8jjj2kwh9ndls14ccr9kh6n8hk0x-bedtools-2.31.1/bin:/gnu/store/zjk7ajs0fq88d228y18llhyk340b1vk7-parallel-20251122/bin:$PATH
date; hostname; $IMPG --version
awk -F'\t' '$1 !~ /chrM$/ {if ($3 > L[$1]) L[$1] = $3} END {for (c in L) print c "\t" L[c]}' $D/windows.tsv > $W/len.tsv
for e in 13p Xp 4q 10q 1p 7p 5q 16q 3p 8q 2p 18q; do c=CHM13#0#chr${e%?}; L=$(awk -v c=$c '$1 == c {print $2}' $W/len.tsv); [ -n "$L" ]
  for i in $(seq 0 9); do if [ ${e: -1} = p ]; then echo -e "$c\t$((i * 100000))\t$(((i + 1) * 100000))"; else echo -e "$c\t$((L - (i + 1) * 100000))\t$((L - i * 100000))"; fi; done
done > $W/windows.tsv
echo "pilot windows $(wc -l < $W/windows.tsv)"
for T in 50000 20000 10000 5000; do
  mkdir -p $W/t$T; export IMPG IDX PL OD=$W/t$T T; t0=$(date +%s)
  parallel -j 8 --colsep '\t' --halt now,fail=1 'set -o pipefail; f=$OD/{1}_{2}_{3}.paf.gz; [ -s $f ] || { $IMPG query --alignment-list $PL -i $IDX -r {1}:{2}-{3} -x -m 5 --min-identity 0.98 --min-transitive-len $T -l 3000 -o paf -t 2 -v 0 | gzip > $f.part && mv $f.part $f; }' :::: $W/windows.tsv
  echo "[$(date -Is)] min-transitive-len $T: $(ls $W/t$T | grep -c 'paf.gz$') windows, $(( $(date +%s) - t0 )) s wall with 8 parallel queries, $(du -sh $W/t$T | cut -f1)"
  bash $D/process_paf.sh $W/t$T $O/pilot tl$T $A 16
done
date
