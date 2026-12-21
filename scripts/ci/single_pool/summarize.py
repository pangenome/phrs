"""Sums per community and arm of the pool_scan.py tables, all 10 kb bins. usage: summarize.py C1.tsv C2.tsv ... > single_pool.tsv
nearest_other = share of other-arm flanks among the most similar ones, expected = share of other-arm flanks among all compared ones (sums over target flanks and bins)."""
import csv, sys, os, collections as C
print("community\tarm\tflanks\tflank_bins\tnearest_other\texpected\tmean_same\tmean_other")
for f in sys.argv[1:]:
    t = C.defaultdict(lambda: [set(), 0, 0., 0., 0., 0.])
    for x in csv.DictReader(open(f), delimiter="\t"):
        if x["bin"] == "-1": continue
        s, o = int(x["n_same"]), int(x["n_other"]); v = t[x["arm"]]; v[0].add(x["window"]); v[1] += 1
        for i, y in enumerate((float(x["nearest_other_share"]), o / (s + o), float(x["mean_same"]), float(x["mean_other"])), 2): v[i] += y
    for a, v in sorted(t.items()): print(os.path.basename(f)[:-4], a, len(v[0]), v[1], *(f"{y:.4f}" for y in v[2:]), sep="\t")
