#!/usr/bin/env python3
"""Exploratory arm-level checks of the mouse Mantel inputs."""
import csv, os, sys
from collections import defaultdict
import numpy as np
from scipy.stats import rankdata

M = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask"
GATE = f"{M}/gate"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]

def read_dist(p):
    rows = [l.rstrip("\n").split("\t") for l in open(p)]
    arms = rows[0][1:]
    d = {}
    for r in rows[1:]:
        for b, v in zip(arms, r[1:]):
            if v not in ("", "NA", "nan"):
                d[(r[0], b)] = float(v)
    return arms, d

def read_contact(p, col="hic_contact_norm"):
    acc = defaultdict(list)
    n = nself = nempty = 0
    for r in csv.DictReader(open(p), delimiter="\t"):
        n += 1
        a, b = r["arm_a"], r["arm_b"]
        if a == b:
            nself += 1; continue
        v = r.get(col) or r.get("hic_contact_raw")
        if not v:
            nempty += 1; continue
        acc[tuple(sorted((a, b)))].append(float(v))
    return {k: float(np.mean(v)) for k, v in acc.items()}, n, nself, nempty

arms, dist = read_dist(f"{GATE}/mouse.dist_matrix.tsv")
print("dist arms", len(arms), "cells", len(dist), "pairs", len(set(tuple(sorted(k)) for k in dist)))
for variant, cdir in [("nomask", f"{M}/contact_nomask"),
                      ("sat050_orig", f"{M}/contact_sat_origphr"),
                      ("sat025_orig", f"{M}/contact_sat025_origphr"),
                      ("sat090_orig", f"{M}/contact_sat090_origphr")]:
    con, n, nself, nempty = read_contact(f"{cdir}/mouse_leptotene_phr_20000bp_seqlevel.tsv")
    print(f"\n{variant}: rows {n}, self {nself}, empty {nempty}, arm pairs {len(con)}")
    keys = sorted(k for k in con if k in dist)
    print("  keys in dist:", len(keys))
    x = np.array([1 - dist[k] for k in keys]); y = np.array([con[k] for k in keys])
    print("  similarity quantiles", np.round(np.quantile(x, [0, .25, .5, .75, .9, 1]), 4))
    print("  contact quantiles", np.round(np.quantile(y, [0, .25, .5, .75, .9, 1]), 6))
    print("  sim>0:", int((x > 0).sum()), "contact>0:", int((y > 0).sum()))
    print("  spearman all:", round(np.corrcoef(rankdata(x), rankdata(y))[0, 1], 4))
    nz = (x > 0) & (y > 0)
    print("  spearman both>0:", round(np.corrcoef(rankdata(x[nz]), rankdata(y[nz]))[0, 1], 4), "n", int(nz.sum()))
    # top contacts
    top = sorted(keys, key=lambda k: -con[k])[:8]
    for k in top:
        print(f"    {k[0]}--{k[1]} sim={1-dist[k]:.4f} con={con[k]:.6g}")
    # high similarity pairs
    hi = sorted(keys, key=lambda k: -(1 - dist[k]))[:8]
    for k in hi:
        print(f"    hi {k[0]}--{k[1]} sim={1-dist[k]:.4f} con={con[k]:.6g}")
