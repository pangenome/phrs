#!/usr/bin/env python3
"""Corrects the distance classes of a simulation (option --dist of sim_porec_null.py) for the contacts lost between the simulated read and the final map (alignment, duplicate filter). Contacts by distance are
counted in the unique sequence next to the PHR of every end (flank_start to flank_end, 5 kb bins) in the real and in the simulated map, every end gets the same weight in both, and each class of distance is multiplied
by real / simulated share. usage: adjust_distances.py DOMAINS_TSV REAL_MCOOL SIM_MCOOL DIST_IN DIST_OUT"""
import csv, sys, cooler, numpy as np
D = list(csv.DictReader(open(sys.argv[1]), delimiter="\t")); E = np.array([200, 5000, 10000, 15000, 20000, 30000, 50000, 75000, 100000, 150000, 200000, 300000, 400000, 500000]); n = len(E) - 1; cl = np.searchsorted(E, np.arange(100) * 5000 + 2500, side="right") - 1
def hist(p):
    m = cooler.Cooler(p + "::resolutions/5000").matrix(balance=False, sparse=True); H = np.zeros((len(D), 100))
    for i, d in enumerate(D):
        a, b = int(d["flank_start"]), int(d["flank_end"])
        if b - a < 10000: continue
        t = m.fetch(f"{d['chrom']}:{a}-{b}").tocoo(); k = (t.col >= t.row) & (t.col - t.row < 100); H[i] = np.bincount((t.col - t.row)[k], weights=t.data[k], minlength=100)
    return H
R, S = hist(sys.argv[2]), hist(sys.argv[3]); k = (R.sum(1) >= 100) & (S.sum(1) >= 100); w = R[k].sum(1); S = (S[k] / S[k].sum(1)[:, None] * w[:, None]).sum(0); R = R[k].sum(0); r = np.array([R[cl == i].sum() for i in range(n)]) / R.sum(); s = np.array([S[cl == i].sum() for i in range(n)]) / S.sum(); f = r / np.maximum(s, 1e-9)
print(f"{k.sum()} of {len(D)} ends with 100 contacts or more in both maps, short/far real {R[:2].sum() / R[2:].sum():.3f} simulated {S[:2].sum() / S[2:].sum():.3f}"); [print(f"{E[i]}-{E[i+1]}\treal {r[i]:.4f}\tsimulated {s[i]:.4f}\tfactor {f[i]:.3f}") for i in range(n)]
with open(sys.argv[5], "w") as o:
    print("lo", "hi", "pairs", sep="\t", file=o)
    for l in csv.DictReader(open(sys.argv[4]), delimiter="\t"): print(l["lo"], l["hi"], int(round(int(l["pairs"]) * f[np.searchsorted(E, int(l["lo"]), side="right") - 1])), sep="\t", file=o)
