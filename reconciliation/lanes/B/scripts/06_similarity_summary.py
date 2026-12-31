#!/usr/bin/env python3
"""Lane B: contact-level summary of retention versus continuous similarity (Jaccard = 1 - arm distance).

Output: tables/retention_similarity_summary.tsv
"""
import csv, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from laneB_lib import GenomeData

OUTDIR = "/home/erikg/phrs/reconciliation/lanes/B/tables"
GENOMES = ("CHM13", "HG002")
ARMSETS = (0, 3)


def main():
    rows = []
    for G in GENOMES:
        d = GenomeData(G, 50000)
        for armset in ARMSETS:
            A = d.arm_setup(armset)
            n = d.nP
            pair_sim = {}
            for t, (i, j) in enumerate(A["pairs"]):
                pair_sim[(min(i, j), max(i, j))] = A["sim_pairs"][t]
            sim_k = np.full(n, np.nan)
            cls_k = np.full(n, -1, int)
            for k in range(n):
                i, j = A["a1"][k], A["a2"][k]
                if i >= 0 and j >= 0 and i != j:
                    key = (min(i, j), max(i, j))
                    if key in pair_sim:
                        sim_k[k] = pair_sim[key]
                        c = A["cls_map"].get(frozenset((i, j)), None)
                        if c is not None:
                            cls_k[k] = c
            univ_pub = A["karm"] & d.wfin
            univ_ex = d.m_in & univ_pub
            step_dict = dict(d.steps_all)
            jobs = [("pub_bins_all", "pub_bins", univ_pub, np.ones(n, bool)),
                    ("pub_bins_to_exact", "pub_bins", univ_pub, step_dict["ex_all"])]
            for name, mask in d.steps_all:
                if name.startswith("ex_"):
                    jobs.append((name, "exact_window", univ_ex, mask))
            for step, univ_name, univ, fmask in jobs:
                m_u = univ & ~np.isnan(sim_k)
                m_r = m_u & fmask
                nu, nr = int(m_u.sum()), int(m_r.sum())
                if nu == 0:
                    continue
                y = fmask[m_u].astype(float)
                x = sim_k[m_u]
                pb = float(np.corrcoef(x, y)[0, 1]) if y.std() > 0 and x.std() > 0 else np.nan
                w = A["val"][np.nonzero(m_u)[0]]
                wmean_u = float(np.sum(w * x) / np.sum(w)) if np.sum(w) != 0 else np.nan
                wr = A["val"][np.nonzero(m_r)[0]]
                xr = sim_k[m_r]
                wmean_r = float(np.sum(wr * xr) / np.sum(wr)) if np.sum(wr) != 0 else np.nan
                # class weight retention top/low
                cu = [m_u & (cls_k == c) for c in range(3)]
                cr = [m_r & (cls_k == c) for c in range(3)]
                wr_class = [float(A["val"][np.nonzero(cr[c])[0]].sum()) /
                            float(A["val"][np.nonzero(cu[c])[0]].sum())
                            if float(A["val"][np.nonzero(cu[c])[0]].sum()) > 0 else np.nan
                            for c in range(3)]
                ratio = wr_class[2] / wr_class[0] if wr_class[0] > 0 else np.nan
                rows.append([G, 50000, armset, step, univ_name, nu, nr,
                             float(x.mean()), float(xr.mean()) if nr else np.nan, pb,
                             wmean_u, wmean_r, ratio,
                             float(y.mean()) if nu else np.nan])
        print(f"# {G} done", flush=True)
    with open(f"{OUTDIR}/retention_similarity_summary.tsv", "w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["genome", "res", "armset", "step", "universe", "n_universe", "n_retained",
                    "mean_sim_universe", "mean_sim_retained", "point_biserial_r_sim_retained",
                    "weighted_mean_sim_universe", "weighted_mean_sim_retained",
                    "top_low_weight_retention_ratio", "overall_retention_count"])
        for r in rows:
            w.writerow([f"{x:.6g}" if isinstance(x, float) and np.isfinite(x) else ("nan" if isinstance(x, float) else x)
                        for x in r])
    print("wrote retention_similarity_summary.tsv")


if __name__ == "__main__":
    main()
