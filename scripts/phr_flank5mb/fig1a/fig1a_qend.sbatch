#!/bin/bash
#SBATCH -J fig1aqend
#SBATCH -p allnodes
#SBATCH -w tux09
#SBATCH -c 16
#SBATCH -t 12:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/logs/%x.%j.log
# R3-M2 q-end profiles with windows anchored at the q telomere: for every CHM13 chromosome (chrM excluded) of length L,
# 50 windows [L - (i + 1) * 100 kb, L - i * 100 kb), i = 0..49, so the window next to the q telomere is always 100 kb
# (the survey tiles from position 0 and leaves a q-end remnant, < 50 kb on 11 chromosomes, that impg cannot query with
# --min-transitive-len 50000). Same impg, index, options (-x -m 5 --min-identity 0.98 --min-transitive-len 50000 -l 3000)
# and table script (process_paf.sh) as fig1a_table.sbatch.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/fig1a; O=$D/out; mkdir -p $O
IMPG=/scratch/guarracino/tmp/phrs/survold/target/release/impg; IDX=/scratch/guarracino/tmp/phrs/survold/survey.impg; PL=/scratch/guarracino/tmp/phrs/survidx/paf.list
A=/moosefs/guarracino/HPRCv2/coverage/hprc25272-wf/hprcv2.chromAlias.txt
W=/scratch/guarracino/tmp/phrs/fig1a; mkdir -p $W/tmp; export TMPD=$W/tmp
export PATH=/gnu/store/zh9z8jjj2kwh9ndls14ccr9kh6n8hk0x-bedtools-2.31.1/bin:/gnu/store/zjk7ajs0fq88d228y18llhyk340b1vk7-parallel-20251122/bin:$PATH
date; hostname; $IMPG --version; parallel --version | head -1
awk -F'\t' '$1 !~ /chrM$/ {if ($3 > L[$1]) L[$1] = $3} END {for (c in L) for (i = 0; i < 50; i++) {e = L[c] - i * 100000; s = e - 100000; if (s >= 0) print c "\t" s "\t" e}}' $D/windows.tsv | sort -k1,1V -k2,2n > $D/windows_qend.tsv
echo "q-end windows $(wc -l < $D/windows_qend.tsv) on $(cut -f1 $D/windows_qend.tsv | sort -u | wc -l) chromosomes"
mkdir -p $W/qend; export IMPG IDX PL OD=$W/qend
parallel -j 8 --colsep '\t' --halt now,fail=1 'set -o pipefail; f=$OD/{1}_{2}_{3}.paf.gz; [ -s $f ] || { $IMPG query --alignment-list $PL -i $IDX -r {1}:{2}-{3} -x -m 5 --min-identity 0.98 --min-transitive-len 50000 -l 3000 -o paf -t 2 -v 0 | gzip > $f.part && mv $f.part $f; }' :::: $D/windows_qend.tsv
echo "[$(date -Is)] $(ls $W/qend | grep -c 'paf.gz$') window PAFs"
bash $D/process_paf.sh $W/qend $O/hprc25272-wf.CHM13 100kb-xm5-id098-l50000-o3000-qend $A 16
zcat $O/hprc25272-wf.CHM13.100kb-xm5-id098-l50000-o3000-qend.tsv.gz | wc -l
date
