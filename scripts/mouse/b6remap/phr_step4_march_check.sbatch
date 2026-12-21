#!/bin/bash
#SBATCH -J phr_step4_check
#SBATCH -p workers,tux
#SBATCH -c 48
#SBATCH --mem=60G
#SBATCH -t 6:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# Known-answer check for phr_recall_b6xy.sbatch step 4: the final human impg (0.4.1 f773342) and caller (md5 c9799c9a) with the mouse parameters,
# on the March mouse PAFs (subtelo_1Mb/all-vs-all.p95, 78 ends of B6 + CAST). Compares the regions table with the March one
# (subtelo_1Mb/mouse.all-vs-all.p95.id95.len.tsv, made with an impg build deleted since) row by row.
set -euxo pipefail
date; hostname
M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/subtelo_1Mb; O=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/phr_step4_check
IMPG=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg; CALLER=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/mask/find-multichr-regions-incremental.py
export PATH=/moosefs/guarracino/condatools/hicexplorer/3.7.4/bin:$PATH
[ ! -e $O ] || { echo "ERROR $O exists"; exit 1; }; W=/scratch/guarracino/tmp/phrs/phrchk.$SLURM_JOB_ID; mkdir -p $W/bin $O.part; trap 'rm -rf $W' EXIT
ln -s $IMPG $W/bin/impg; export PATH=$W/bin:$PATH; echo "impg $(impg --version), caller md5 $(md5sum < $CALLER | cut -c1-32), python $(command -v python3)"
cp $M/all-vs-all.p95/*.paf.gz $W/; ls $W/*.paf.gz > $W/paf.list; echo "PAFs $(wc -l < $W/paf.list)"
$IMPG index --alignment-list $W/paf.list -i $W/idx.impg -t 48
python3 $CALLER --paf-list $W/paf.list -i $W/idx.impg --fai $M/mouse_subtelo_1Mb_trimmed.fa.gz.fai --window 5000 --step 5000 --max 1000000 \
  --min-identity 0.95 --min-output-length 3000 --min-diff-chrs 2 --min-count 1 --min-consecutive-stop 4 --threads 48 --verbose \
  --per-window-output $O.part/per_window.tsv > $O.part/regions.tsv 2> $O.part/caller.log
python3 - $M/mouse.all-vs-all.p95.id95.len.tsv $O.part/regions.tsv > $O.part/compare.txt <<'P'
import sys, csv
r = lambda f: {x["seq"]: x for x in csv.DictReader(open(f), delimiter="\t")}
a, b = r(sys.argv[1]), r(sys.argv[2]); print("rows March", len(a), "now", len(b), "same ends", len(set(a) & set(b)))
cols = ["region_start", "region_end", "chrs_involved", "arms_involved"]
diff = [s for s in sorted(set(a) & set(b)) if any(a[s][c] != b[s][c] for c in cols)]
print("ends with any difference in", cols, ":", len(diff))
for s in diff: print(s, *[f"{c}: {a[s][c]} -> {b[s][c]}" for c in cols if a[s][c] != b[s][c]], sep="\n  ")
P
cat $O.part/compare.txt; mv $O.part $O; date; echo done
