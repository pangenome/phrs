#!/usr/bin/env python3
"""95% interval of the Spearman correlation between median telomere length per chromosome end and how homogenized the end is (R1-m12).

Ends of one community resemble each other in both variables, so ends are not independent: the bootstrap draws whole communities with
replacement, and an end without a community is its own group. Medians come from telomere_length_by_end.py (LENGTHS.tsv). The ratio
(divergence to the closest arm on another chromosome / allelic divergence) is recomputed unrounded from HET.json and must agree with
the two-decimal column of LENGTHS.tsv. Two sets: without the acrocentric short arms, X and Y, and all ends with a ratio.
Also printed: the clustering of each variable (share of the rank variance within groups, permutation p), the leave-one-community-out
range, and the interval without the ends that have no community.
usage: telomere_length_community_bootstrap.py LENGTHS.tsv HET.json [REPLICATES=100000] [SEED=20261222]"""
import csv, json, sys, time
from collections import defaultdict
import numpy as np
from scipy.stats import rankdata
lengths, het = sys.argv[1:3]; B = int(sys.argv[3]) if len(sys.argv) > 3 else 100000; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 20261222
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
log(f"inputs {lengths}, {het}; {B} replicates, seed {seed}")
ale, para = {}, defaultdict(list)
for r in json.load(open(het))["pairs"]:
    x, y, v = r["arm_a"], r["arm_b"], float(r["d_median_record"])
    if x == y: ale[x] = v
    elif x.rsplit("_", 1)[0] != y.rsplit("_", 1)[0]: para[x].append(v); para[y].append(v)
rows = []
for r in csv.DictReader(open(lengths), delimiter="\t"):
    if r["ratio"] == "NA": log(f"dropped {r['arm']}: no ratio"); continue
    q = min(para[r["arm"]]) / ale[r["arm"]]
    if abs(q - float(r["ratio"])) > 0.00501: sys.exit(f"FATAL {r['arm']}: ratio {q} from {het}, {r['ratio']} in {lengths}")
    rows.append((r["arm"], r["community"], int(r["median_telomere_bp"]), q))
log(f"{len(rows)} ends, every ratio agrees with the table")
rho = lambda a, b: np.corrcoef(rankdata(a), rankdata(b))[0, 1]
left_out = lambda a: a in ("chr13_p", "chr14_p", "chr15_p", "chr21_p", "chr22_p") or a.startswith(("chrX", "chrY"))
rng = np.random.default_rng(seed)
for lab, sel in (("without acrocentric p, X and Y", [r for r in rows if not left_out(r[0])]), ("all ends with a ratio", rows)):
    for sub, s in (("", sel), (", only ends with a community", [r for r in sel if r[1] != "none"])):
        x, y = np.array([r[2] for r in s], float), np.array([r[3] for r in s]); g = np.array([r[0] if r[1] == "none" else r[1] for r in s]); u = np.unique(g); I = [np.flatnonzero(g == c) for c in u]
        b = np.array([rho(x[j], y[j]) for j in (np.concatenate([I[k] for k in rng.integers(0, len(u), len(u))]) for _ in range(B if not sub else B // 5))])
        loo = [rho(np.delete(x, i), np.delete(y, i)) for i in I]
        w = lambda r: sum(((r[i] - r[i].mean()) ** 2).sum() for i in I) / ((r - r.mean()) ** 2).sum()
        cl = [(w(r), (1 + sum(w(rng.permutation(r)) <= w(r) for _ in range(5000))) / 5001) for r in (rankdata(x), rankdata(y))]
        print(f"{lab}{sub}: {len(s)} ends in {len(u)} groups ({sum(r[1] == 'none' for r in s)} ends without a community), Spearman rho {rho(x, y):.4f}, 95% {np.percentile(b, 2.5):.4f} to {np.percentile(b, 97.5):.4f} ({len(b)} replicates over groups), "
              f"leaving out one group {min(loo):.3f} to {max(loo):.3f}; rank variance within groups: telomere length {cl[0][0]:.3f} (p {cl[0][1]:.4f}), ratio {cl[1][0]:.3f} (p {cl[1][1]:.4f})")
log("done")
