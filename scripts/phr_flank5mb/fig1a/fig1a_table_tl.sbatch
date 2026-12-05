#!/bin/bash
#SBATCH -J fig1atl
#SBATCH -p allnodes
#SBATCH -w tux09
#SBATCH -c 16
#SBATCH -t 3-00:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/logs/%x.%j.log
# Fig. 1A survey with a lower --min-transitive-len (TL, first argument), otherwise as fig1a_table.sbatch (-x -m 5 --min-identity 0.98
# -l 3000, same impg, index and process_paf.sh): all 31,185 non-chrM windows tiled from position 0, plus the 1,200 windows anchored
# at the q telomere (windows_qend.tsv, fig1a_qend.sbatch). Windows shorter than TL get an empty PAF (impg refuses ranges below
# --min-transitive-len). The pilot fig1a_translen_pilot.sbatch showed 50 kb misses partners at known sharing ends (4q, 10q).
# usage: sbatch fig1a_table_tl.sbatch TL
set -euxo pipefail
TL=$1
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/fig1a; O=$D/out; mkdir -p $O
IMPG=/scratch/guarracino/tmp/phrs/survold/target/release/impg; IDX=/scratch/guarracino/tmp/phrs/survold/survey.impg; PL=/scratch/guarracino/tmp/phrs/survidx/paf.list
A=/moosefs/guarracino/HPRCv2/coverage/hprc25272-wf/hprcv2.chromAlias.txt
W=/scratch/guarracino/tmp/phrs/fig1a; mkdir -p $W/tmp_tl$TL; export TMPD=$W/tmp_tl$TL
export PATH=/gnu/store/zh9z8jjj2kwh9ndls14ccr9kh6n8hk0x-bedtools-2.31.1/bin:/gnu/store/zjk7ajs0fq88d228y18llhyk340b1vk7-parallel-20251122/bin:$PATH
date; hostname; $IMPG --version; parallel --version | head -1; echo "min-transitive-len $TL"
run () {  # $1 windows tsv, $2 out dir
  mkdir -p $2; export IMPG IDX PL OD=$2 TL
  parallel -j 8 --colsep '\t' --halt now,fail=1 'set -o pipefail; f=$OD/{1}_{2}_{3}.paf.gz; [ -s $f ] || [ $(({3} - {2})) -lt $TL ] && { [ -s $f ] || printf "" | gzip > $f; true; } || { $IMPG query --alignment-list $PL -i $IDX -r {1}:{2}-{3} -x -m 5 --min-identity 0.98 --min-transitive-len $TL -l 3000 -o paf -t 2 -v 0 | gzip > $f.part && mv $f.part $f; }' :::: $1
  echo "[$(date -Is)] $2: $(ls $2 | grep -c "paf.gz$") window PAFs"
}
t0=$(date +%s); run $D/windows_qend.tsv $W/qend_tl$TL; echo "q-end windows $(( $(date +%s) - t0 )) s"
bash $D/process_paf.sh $W/qend_tl$TL $O/hprc25272-wf.CHM13 100kb-xm5-id098-l${TL}-o3000-qend $A 16
t0=$(date +%s); run $D/windows.tsv $W/l3000_tl$TL; echo "full run $(( $(date +%s) - t0 )) s"
bash $D/process_paf.sh $W/l3000_tl$TL $O/hprc25272-wf.CHM13 100kb-xm5-id098-l${TL}-o3000 $A 16
for f in $O/hprc25272-wf.CHM13.100kb-xm5-id098-l${TL}-o3000-qend.tsv.gz $O/hprc25272-wf.CHM13.100kb-xm5-id098-l${TL}-o3000.tsv.gz; do echo "$f $(zcat $f | wc -l) lines"; done
date
