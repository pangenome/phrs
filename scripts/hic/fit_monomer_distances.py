#!/usr/bin/env python3
"""Distances of the monomers of simulated Pore-C and CiFi reads that give the distances of the real contacts. sim_porec_null.py places every monomer at a distance s from the first one, and all pairs of
monomers of a read become contacts, so the weights of the classes of s are changed until the simulated contacts follow the real ones by distance (5 kb bins, up to 500 kb, 25 rounds).
usage: fit_monomer_distances.py REAL_COUNTS_BY_BIN.txt OUT.tsv   (real counts: contacts at 0, 1, 2 ... 100 bins of 5 kb in the 5 Mb after the flank of every end)"""
import sys, numpy as np
R = np.loadtxt(sys.argv[1])[:100]; R /= R.sum(); E = np.array([200, 5000, 10000, 15000, 20000, 30000, 50000, 75000, 100000, 150000, 200000, 300000, 400000, 500000]); n = len(E) - 1; rng = np.random.default_rng(1)
cl = np.searchsorted(E, np.arange(100) * 5000 + 2500, side="right") - 1; T = np.array([R[cl == i].sum() for i in range(n)]); w = T.copy()
def run(w, m=400000):
    k = np.minimum(20, 2 + rng.poisson(2, m)); H = np.zeros(100)
    for v in range(2, k.max() + 1):
        q = int((k == v).sum())
        if not q: continue
        c = rng.choice(n, (q, v - 1), p=w / w.sum()); s = np.exp(rng.uniform(np.log(E[c]), np.log(E[c + 1]))) * rng.choice([-1, 1], (q, v - 1)); x = np.column_stack([np.zeros(q), s]) + rng.uniform(0, 5000, (q, 1)) + 5e6; b = (x // 5000).astype(int); i, j = np.triu_indices(v, 1); d = np.abs(b[:, i] - b[:, j]).ravel(); H += np.bincount(d[d < 100], minlength=100)
    return H / H.sum()
for r in range(25):
    h = run(w); t = np.array([h[cl == i].sum() for i in range(n)]); w = w * T / np.maximum(t, 1e-9); w /= w.sum()
h = run(w); t = np.array([h[cl == i].sum() for i in range(n)]); print("class of 5 kb bins, real and simulated share of the contacts"); [print(f"{E[i]}-{E[i+1]}\t{T[i]:.4f}\t{t[i]:.4f}\tweight {w[i]:.4f}") for i in range(n)]
with open(sys.argv[2], "w") as o:
    print("lo", "hi", "pairs", sep="\t", file=o)
    for i in range(n):
        g = np.unique(np.round(np.geomspace(E[i], E[i + 1], 9)).astype(int)); [print(a, b, int(round(w[i] / (len(g) - 1) * 1e7)), sep="\t", file=o) for a, b in zip(g, g[1:])]
