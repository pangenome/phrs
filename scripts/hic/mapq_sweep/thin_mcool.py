#!/usr/bin/env python3
"""Randomly thin the raw contacts of one mcool to the depth of another (binomial draw per pixel, one fraction per resolution).
--match phr: fraction = inter-chromosomal contacts between PHR windows in TARGET / in SOURCE. --match total: all contacts. --match none: copy, fraction 1.
Writes OUT.mcool with the resolutions 50000 and 20000 (unbalanced; rebalance_stats.sbatch balances) and logs counts before and after."""
import argparse, itertools, sys
import cooler, numpy as np, pandas as pd
a = argparse.ArgumentParser(); [a.add_argument(f"--{x}", required=True) for x in ("source", "target", "bed", "match", "seed", "out")]; a = a.parse_args()
D = pd.read_csv(a.bed, sep="\t", header=None, names=["c", "s", "e", "n"]); rng = np.random.default_rng(int(a.seed))
def windows(c):  # PHR index per bin (-1 none) and chromosome id per bin
    b = c.bins()[["chrom", "start", "end"]][:]; w = np.full(len(b), -1)
    for i, d in enumerate(D.itertuples()):
        lo, hi = c.extent((d.c, d.s, d.e)); w[lo:hi] = i
    return w, b["chrom"].cat.codes.values if hasattr(b["chrom"], "cat") else pd.factorize(b["chrom"])[0]
def chunks(c, n=20_000_000):
    for i in range(0, c.info["nnz"], n): yield c.pixels()[i:i + n][["bin1_id", "bin2_id", "count"]]
def phr(p, w, k):
    i, j = p["bin1_id"].values, p["bin2_id"].values
    return int(p["count"].values[(w[i] >= 0) & (w[j] >= 0) & (k[i] != k[j])].sum())
def count(c):
    w, k = windows(c); t = q = 0
    for p in chunks(c): t += int(p["count"].sum()); q += phr(p, w, k)
    return t, q
for r in (50000, 20000):
    S, T = (cooler.Cooler(f"{x}::resolutions/{r}") for x in (a.source, a.target)); (st, sp), (tt, tp) = count(S), count(T)
    f = {"phr": tp / sp, "total": tt / st, "none": 1.0}[a.match]; w, k = windows(S); kept = [0, 0]
    print(f"{r} bp source total {st} PHR-PHR {sp}; target total {tt} PHR-PHR {tp}; match {a.match} fraction {f:.6f} seed {a.seed}", flush=True)
    if not 0 < f <= 1: sys.exit(f"ERROR fraction {f}")
    def gen():
        for p in chunks(S):
            p = p.copy(); p["count"] = rng.binomial(p["count"].values, f); p = p[p["count"] > 0]
            kept[0] += int(p["count"].sum()); kept[1] += phr(p, w, k); yield p
    cooler.create_cooler(f"{a.out}::resolutions/{r}", S.bins()[["chrom", "start", "end"]][:], gen(), ordered=True, mode="w" if r == 50000 else "a")
    print(f"{r} bp thinned total {kept[0]} PHR-PHR {kept[1]}", flush=True)
