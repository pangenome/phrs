#!/bin/bash
#SBATCH -J fig1atab
#SBATCH -p allnodes
#SBATCH -w tux09
#SBATCH -c 16
#SBATCH -t 3-00:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/logs/%x.%j.log
# Fig. 1A table with a 3 kb output-length filter. The published table (data/hprc25272-wf.CHM13.100kb-xm5-id098-l50000.tsv.gz)
# is reproduced by impg 8514a0f query -x -m 5 --min-identity 0.98 --min-transitive-len 50000 with NO --min-output-length.
# Step A: rebuild 300 windows without -l with the same impg, index and table script (process_paf.sh, only its temp
# directory moved from /scratch to a job dir) and require identical rows. Windows shorter than 50 kb (11 chromosome-end remnants) get an empty PAF:
# impg refuses ranges below --min-transitive-len, and the published table has 0 alignments for them. Step B: all 31,185 non-chrM windows with -l 3000.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/fig1a; O=$D/out; mkdir -p $O
IMPG=/scratch/guarracino/tmp/phrs/survold/target/release/impg; IDX=/scratch/guarracino/tmp/phrs/survold/survey.impg; PL=/scratch/guarracino/tmp/phrs/survidx/paf.list
A=/moosefs/guarracino/HPRCv2/coverage/hprc25272-wf/hprcv2.chromAlias.txt
W=/scratch/guarracino/tmp/phrs/fig1a; mkdir -p $W/tmp; export TMPD=$W/tmp
export PATH=/gnu/store/zh9z8jjj2kwh9ndls14ccr9kh6n8hk0x-bedtools-2.31.1/bin:/gnu/store/zjk7ajs0fq88d228y18llhyk340b1vk7-parallel-20251122/bin:$PATH
date; hostname; $IMPG --version; bedtools --version; parallel --version | head -1
run () {  # $1 windows tsv, $2 out dir, $3 extra impg args
  mkdir -p $2; export IMPG IDX PL OD=$2 XA="$3"
  parallel -j 8 --colsep '\t' --halt now,fail=1 'set -o pipefail; f=$OD/{1}_{2}_{3}.paf.gz; [ -s $f ] || [ $(({3} - {2})) -lt 50000 ] && { [ -s $f ] || printf "" | gzip > $f; true; } || { $IMPG query --alignment-list $PL -i $IDX -r {1}:{2}-{3} -x -m 5 --min-identity 0.98 --min-transitive-len 50000 $XA -o paf -t 2 -v 0 | gzip > $f.part && mv $f.part $f; }' :::: $1
  echo "[$(date -Is)] $2: $(ls $2 | grep -c "paf.gz$") window PAFs"
}
t0=$(date +%s)
run $D/pilot.tsv $W/pilotB ""
echo "pilot $(( $(date +%s) - t0 )) s"
bash $D/process_paf.sh $W/pilotB $W/pilotB_tab id098 $A 16
python3 - $W/pilotB_tab.id098.tsv.gz $D/old_table.tsv.gz <<'P'
import sys, gzip
new = {tuple(l.split("\t")[:3]): l for l in gzip.open(sys.argv[1], "rt") if not l.startswith("chrom")}
old = {tuple(l.split("\t")[:3]): l for l in gzip.open(sys.argv[2], "rt") if tuple(l.split("\t")[:3]) in new}
col = lambda l, i: [l.rstrip("\n").split("\t")[j] for j in i]
fig = [k for k in new if k not in old or col(new[k], (5, 6, 7)) != col(old[k], (5, 6, 7))]  # haplotypes, samples, chromosome-haplotype list
oth = [k for k in new if k in old and k not in fig and new[k] != old[k]]
print(f"pilot rows {len(new)}, matched in the published table {len(old)}, different in the columns the figure uses {len(fig)}, different only in alignment counts or mean identity {len(oth)}")
for k in (fig + oth)[:8]: print("NEW", new[k].strip()[:300]); print("OLD", (old.get(k) or "missing").strip()[:300])
sys.exit(1 if fig or len(old) != len(new) else 0)
P
t0=$(date +%s)
run $D/windows.tsv $W/l3000 "-l 3000"
echo "full run $(( $(date +%s) - t0 )) s"
bash $D/process_paf.sh $W/l3000 $O/hprc25272-wf.CHM13 100kb-xm5-id098-l50000-o3000 $A 16
zcat $O/hprc25272-wf.CHM13.100kb-xm5-id098-l50000-o3000.tsv.gz | wc -l
date
