#!/usr/bin/env python3
"""The statistic of the Results on the simulated nulls: per replicate, the number of pairs of arms whose paralogous/allelic
ratio within 10 kb of the telomere is below their ratio beyond 10 kb.
INPUT: REP_DIR with SCENARIO.seedN/divergence_by_distance.tsv (per-base table per arm, written by sim_dupnull_array.sbatch;
octopus01:/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/sim_dupnull/rep100). The simulator pairs the arms chr1_p/chr2_p,
chr3_p/chr4_p, ...; for a pair, paralogous and allelic matches and mismatches are summed over its two arms. Beyond 10 kb =
every bin of the table from 10 kb (10-30 kb in 2 kb bins, 48-50, 98-100, 198-200 kb).
OUTPUT (stdout): one row per replicate. usage: sim_null_arm_pairs.py REP_DIR > OUT.tsv"""
import csv, glob, os, re, sys, time
from collections import defaultdict
log = lambda s: print(f"[{time.strftime('%F %T %Z')}] {s}", file=sys.stderr, flush=True)
files = sorted(glob.glob(sys.argv[1] + "/*.seed*/divergence_by_distance.tsv")); log(f"{len(files)} replicate tables in {sys.argv[1]}")
if not files: raise SystemExit("FATAL: no replicate table")
print("replicate\tscenario\tarm_pairs\tratio_lower_within_10kb\tratio_median_within\tratio_median_beyond")
for p in files:
    rep = os.path.basename(os.path.dirname(p)); d = defaultdict(lambda: [0, 0])
    for r in csv.DictReader(open(p), delimiter="\t"):
        if r["arm"] == "ALL" or r["sat_class"] != "any": continue
        n = int(re.fullmatch(r"chr(\d+)_p", r["arm"]).group(1)); o = d[((n + 1) // 2, r["class"], int(r["bin_kb"].split("-")[1]) <= 10)]
        o[0] += int(r["match"]); o[1] += int(r["mismatch"])
    div = lambda k: d[k][1] / sum(d[k]); pairs = sorted({k[0] for k in d})
    v = [(div((k, "paralog", True)) / div((k, "allelic", True)), div((k, "paralog", False)) / div((k, "allelic", False))) for k in pairs]
    med = lambda x: sorted(x)[len(x) // 2] if len(x) % 2 else sum(sorted(x)[len(x) // 2 - 1:len(x) // 2 + 1]) / 2
    print(f"{rep}\t{rep.split('.')[0]}\t{len(v)}\t{sum(t < b for t, b in v)}\t{med([t for t, b in v]):.4f}\t{med([b for t, b in v]):.4f}")
log("done")
