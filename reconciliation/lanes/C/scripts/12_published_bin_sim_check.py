#!/usr/bin/env python3
"""Recompute arm-level inter-chromosomal Mantel rho for the contact-free Hi-C simulation matrices on the
published 50 kb flank bins (step2/*/stats_50000) and for the real_def control. Output:
tables/published_bin_sim_mantel.tsv
"""
import csv, itertools, os
import numpy as np
from scipy.stats import spearmanr

SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"; FB = f"{SIM}/flank_bridge"
OUT = "/home/erikg/phrs/reconciliation/lanes/C/tables"
DIST = "/home/erikg/phrs/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
rowsd = list(csv.reader(open(DIST), delimiter="\t")); cols = [c for c in rowsd[0] if c]
D = {(x[0], c): float(v) for x in rowsd[1:] for c, v in zip(cols, x[1:])}
arm = lambda a: a.replace("_MATERNAL", "").replace("_PATERNAL", "")
chrom = lambda a: a.rsplit("_", 1)[0]
def mantel(p):
    rows = list(csv.reader(open(p), delimiter="\t")); labs = [r[0] for r in rows[1:]]
    M = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
    A = list(dict.fromkeys(arm(a) for a in labs)); ai = {a: i for i, a in enumerate(A)}
    C = np.zeros((len(A), len(A))); N = np.zeros((len(A), len(A)))
    for i, a in enumerate(labs):
        for j, b in enumerate(labs):
            C[ai[arm(a)], ai[arm(b)]] += M[i, j]; N[ai[arm(a)], ai[arm(b)]] += 1
    C = C / np.maximum(N, 1); C = (C + C.T) / 2
    pairs = [(i, j) for i, j in itertools.combinations(range(len(A)), 2)
             if chrom(A[i]) != chrom(A[j]) and (A[i], A[j]) in D]
    return spearmanr([1.0 - D[(A[i], A[j])] for i, j in pairs], [C[i, j] for i, j in pairs])[0]

rows = []
for G, gd in (("CHM13", "chm13"), ("HG002", "hg002")):
    for tag in ("real_def", "301", "302", "303"):
        p = f"{FB}/step2/{G}.{tag}/stats_50000/{gd}_contact_matrix.tsv"
        if os.path.exists(p):
            rows.append((G, tag, "published_bins", mantel(p)))
with open(f"{OUT}/published_bin_sim_mantel.tsv", "w") as o:
    o.write("genome\trun\tuniverse\tmantel_rho\n")
    for r in rows: o.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.6g}\n")
print(open(f"{OUT}/published_bin_sim_mantel.tsv").read())
