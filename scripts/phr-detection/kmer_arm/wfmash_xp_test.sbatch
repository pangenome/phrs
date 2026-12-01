#!/bin/bash
#SBATCH -J wfxtest
#SBATCH -p allnodes
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 02:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%j.log
# Why wfmash loses alignments inside the Xp 61 bp array (DXYS20): map 40 X/Y p-arm flanks (seed 7) onto one target flank with the paper's
# call (wfmash v0.23.0-41 -p 95 --target-prefix) and with one change at a time; per 5 kb window of the target (0-150 kb), count the query
# flanks with >= 3 kb aligned (X and Y). Variants: paper; -m (mapping only); -F 0.01 and -F 1 (minimizer frequency filter); -n 5; -c 20k.
# usage: sbatch wfmash_xp_test.sbatch TARGET OUT_DIR
set -euxo pipefail
T=$1; O=$2; mkdir -p $O; F=/moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz; WF=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
date; hostname; $WF --version
grep -E "_chr[XY]_parm" $F.fai | cut -f1 | grep -vxF "$T" | shuf -n 40 --random-source=<(yes 7) > $O/queries.txt
grep -c _chrX_ $O/queries.txt; grep -c _chrY_ $O/queries.txt
for v in "paper:" "maponly:-m" "F0.01:-F 0.01" "F1:-F 1" "n5:-n 5" "c20k:-c 20k"; do
  n=${v%%:*}; a=${v#*:}
  /usr/bin/time -v -o $O/$n.time $WF -p 95 $a --target-prefix "$T" -A $O/queries.txt -t 16 $F --quiet > $O/$n.paf
  echo "$n: $(wc -l < $O/$n.paf) records"
done
$PY - $O "$T" <<'P'
import sys, collections
O, T = sys.argv[1], sys.argv[2]
for n in ["paper", "maponly", "F0.01", "F1", "n5", "c20k"]:
    w = collections.defaultdict(lambda: {"X": set(), "Y": set()})
    for l in open(f"{O}/{n}.paf"):
        c = l.split("\t")
        if c[5] != T: continue
        ts, te = int(c[7]), int(c[8]); ch = "X" if "_chrX_" in c[0] else "Y"
        for i in range(ts // 5000, min(30, (te - 1) // 5000 + 1)):
            if min(te, i * 5000 + 5000) - max(ts, i * 5000) >= 3000: w[i][ch].add(c[0])
    print(f"{n:8}", " ".join(f"{len(w[i]['X'])}/{len(w[i]['Y'])}" for i in range(30)))
P
date
