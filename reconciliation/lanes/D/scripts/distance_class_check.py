#!/usr/bin/env python3
"""Lane D: does including distance-from-PHR classes change the similarity-class ratio?

Builds contact-level (distance-bin pair) rows for the six genomes, 0-100 kb and 100-600 kb,
margin >= 3, main arms, then fits the full Poisson model (per-genome intercepts, full
covariates, per-genome arm effects, top/third similarity classes) with and without 15
distance-class fixed effects (5 distance bins per mate, unordered pairs).
Output: tables/distance_class_check.tsv
"""
import collections, csv, gzip, itertools, math, os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import six_genome_poisson as sg

OUT = "/home/erikg/phrs/reconciliation/lanes/D/tables"


def build_rows(win_name, lo, hi, nbins=5):
    step = (hi - lo) / nbins
    clsmap = {min(i, j) * nbins + max(i, j): k for k, (i, j) in
              enumerate((i, j) for i in range(nbins) for j in range(i, nbins))}
    # base arm pair rows to map covariates/offset
    U, base_rows = sg.rows_for(win_name, 3, set())
    base_map = {(r["gi"], r["a"], r["b"]): r for r in base_rows}
    # allowed arms per genome
    allowed = {}
    for gi, g in enumerate(sg.GEN):
        allowed[gi] = {a for a in U if a in sg.NH[g] and a not in sg.EX[g] and a in sg.COV[g]}
    counts = collections.Counter()
    for gi, g in enumerate(sg.GEN):
        with gzip.open(f"{sg.FB}/data_fb/{g}.places.tsv.gz", "rt") as f:
            for x in csv.DictReader(f, delimiter="\t"):
                da, db = int(x["distance_a"]), int(x["distance_b"])
                if not (lo <= da < hi and lo <= db < hi):
                    continue
                if min(int(x["other_a"]), int(x["other_b"])) < 3:
                    continue
                a, b = sg.arm(x["end_a"]), sg.arm(x["end_b"])
                if a not in allowed[gi] or b not in allowed[gi] or sg.base(a) == sg.base(b):
                    continue
                a, b = tuple(sorted((a, b)))
                ia = min(nbins - 1, int((da - lo) / step)); ib = min(nbins - 1, int((db - lo) / step))
                # keep orientation consistent with sorted arms: if arms swapped, swap bins
                if sg.arm(x["end_a"]) > sg.arm(x["end_b"]):
                    ia, ib = ib, ia
                cls = clsmap[min(ia, ib) * nbins + max(ia, ib)]
                counts[(gi, a, b, cls)] += 1
    rows = []
    # full 15-class grid per arm pair so zero-contact distance classes are real Poisson zeros
    for (gi, a, b), r in base_map.items():
        for cls in range(nbins * (nbins + 1) // 2):
            rows.append(dict(gi=gi, a=a, b=b, cls=cls,
                             y=counts.get((gi, a, b, cls), 0), off=r["off"],
                             sim=r["sim"], cv=r["cv"]))
    return U, rows


def design(rows, U, with_dist):
    n = len(rows); gi = np.array([r["gi"] for r in rows])
    y = np.array([r["y"] for r in rows], float); off = np.array([r["off"] for r in rows], float)
    sim = np.array([r["sim"] for r in rows], float)
    top = (sim > sg.q3) * 1.0; mid = ((sim > sg.q2) & (sim <= sg.q3)) * 1.0
    blocks = [np.eye(len(sg.GEN))[gi]]
    allcv = np.array([r["cv"] for r in rows], float)
    C = np.zeros((n, len(sg.GEN) * 8))
    use = allcv[:, :8]
    for g in range(len(sg.GEN)):
        m = gi == g
        V = use.copy()
        if m.any():
            mu_ = V[m].mean(0); sd_ = V[m].std(0); sd_ = np.where(sd_ > 0, sd_, 1.0)
            V = (V - mu_) / sd_
        C[m, g * 8:(g + 1) * 8] = V[m]
    blocks.append(C)
    Z = np.zeros((n, len(sg.GEN) * len(U))); ix = {a: i for i, a in enumerate(U)}
    for k, r in enumerate(rows):
        Z[k, r["gi"] * len(U) + ix[r["a"]]] = 1
        Z[k, r["gi"] * len(U) + ix[r["b"]]] = 1
    blocks.append(Z)
    if with_dist:
        clsarr = np.array([r["cls"] for r in rows])
        for c in range(1, 15):
            blocks.append((clsarr == c).astype(float)[:, None])
    blocks.append(np.c_[top, mid])
    X = np.hstack(blocks)
    return X, y, off


def main():
    rows_out = []
    for win_name, lo, hi in (("0-100kb", 0, 100000), ("100-600kb", 100000, 600000)):
        U, rows = build_rows(win_name, lo, hi, nbins=5)
        for with_dist in (False, True):
            X, y, off = design(rows, U, with_dist)
            b = sg.fit_glm(X, y, off)
            top_coef = float(np.exp(b["b"][-2])); third_coef = float(np.exp(b["b"][-1]))
            out = dict(window=win_name, with_distance_classes=int(with_dist), n_rows=len(rows),
                       n_contacts=float(y.sum()), top_coef=top_coef, third_coef=third_coef,
                       converged=int(b["converged"]))
            if with_dist:
                # last 15+2 columns: 14 distance-class dummies then top/third; collect class coefs
                start = X.shape[1] - 16
                ce = np.exp(b["b"][start:start + 14])
                out["distance_class_min_coef"] = float(ce.min()); out["distance_class_max_coef"] = float(ce.max())
            rows_out.append(out)
            print(win_name, with_dist, out, flush=True)
    pd.DataFrame(rows_out).to_csv(f"{OUT}/distance_class_check.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
