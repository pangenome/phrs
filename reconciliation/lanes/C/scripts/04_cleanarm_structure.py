#!/usr/bin/env python3
"""Structure of the real vs contact-free-simulated exact-window arm-pair matrices on clean arms (armset 3)
and all arms (armset 0): contribution of arm pairs the simulation predicts vs those it predicts zero,
leverage of top pairs, and similarity dependence of the residual background.
"""
import csv, collections
import numpy as np
from scipy.stats import spearmanr

OUT = "/home/erikg/phrs/reconciliation/lanes/C/tables"
DIST = "/home/erikg/phrs/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
rowsd = list(csv.reader(open(DIST), delimiter="\t")); cols = [c for c in rowsd[0] if c]
D = {(x[0], c): float(v) for x in rowsd[1:] for c, v in zip(cols, x[1:])}

rows = list(csv.DictReader(open(f"{OUT}/armpair_real_vs_sim.tsv"), delimiter="\t"))
out = []
for g in ("CHM13", "HG002"):
    for armset in (0, 3):
        sub = [r for r in rows if r["genome"] == g and r["armset"] == str(armset)]
        simw = np.array([float(r["sim_weighted_mean"]) for r in sub])
        realw = np.array([float(r["real_weighted"]) for r in sub])
        raw = np.array([float(r["real_raw_exact"]) for r in sub])
        simraw = np.array([float(r["sim_raw_mean"]) for r in sub])
        sim = np.array([float(r["Similarity"]) for r in sub])
        pos = simw > 1e-15
        nz = realw > 0
        def rr(a, b):
            return spearmanr(a, b)[0] if len(a) > 2 and np.std(a) > 0 and np.std(b) > 0 else np.nan
        out.append(dict(genome=g, armset=armset, arm_pairs=len(sub),
                        real_total_w=realw.sum(), sim_total_w=simw.sum(),
                        sim_positive_pairs=int(pos.sum()),
                        real_w_share_on_sim_positive=float(realw[pos].sum() / realw.sum()),
                        real_raw_share_on_sim_positive=float(raw[pos].sum() / raw.sum()),
                        real_w_share_on_sim_zero=float(realw[~pos].sum() / realw.sum()),
                        n_real_positive= int(nz.sum()), n_real_positive_sim_zero=int((nz & ~pos).sum()),
                        mean_sim_positive_on_simpos=float(sim[pos].mean()) if pos.any() else np.nan,
                        mean_sim_on_simzero=float(sim[~pos].mean()),
                        rho_real_all=rr(sim, realw), rho_sim_all=rr(sim, simw),
                        rho_real_on_simpos=rr(sim[pos], realw[pos]), rho_real_on_simzero=rr(sim[~pos], realw[~pos]),
                        rho_raw_on_simzero=rr(sim[~pos], raw[~pos]),
                        rho_simraw_all=rr(sim, simraw),
                        raw_real_total=raw.sum(), raw_sim_total=simraw.sum()))

with open(f"{OUT}/cleanarm_structure.tsv", "w") as o:
    H = list(out[0].keys()); o.write("\t".join(H) + "\n")
    for r in out:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# leverage of top sim-predicted pairs on clean arms
lev = []
for g in ("CHM13", "HG002"):
    sub = [r for r in rows if r["genome"] == g and r["armset"] == "3"]
    order = sorted(range(len(sub)), key=lambda i: float(sub[i]["sim_weighted_mean"]), reverse=True)
    sim = np.array([float(r["Similarity"]) for r in sub]); realw = np.array([float(r["real_weighted"]) for r in sub])
    full = spearmanr(sim, realw)[0]
    # drop top k sim-weighted pairs (k=1..10) and all sim-positive
    for k in list(range(1, 11)) + ["all_simpos"]:
        if k == "all_simpos":
            drop = {i for i in range(len(sub)) if float(sub[i]["sim_weighted_mean"]) > 1e-15}
        else:
            drop = set(order[:int(k)])
        keep = np.array([i not in drop for i in range(len(sub))])
        lev.append(dict(genome=g, dropped=str(k), n_kept=int(keep.sum()), rho=spearmanr(sim[keep], realw[keep])[0],
                        real_w_dropped=float(realw[~keep].sum()), real_w_share_dropped=float(realw[~keep].sum() / realw.sum())))
with open(f"{OUT}/cleanarm_leverage.tsv", "w") as o:
    H = list(lev[0].keys()); o.write("\t".join(H) + "\n")
    for r in lev:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

print(open(f"{OUT}/cleanarm_structure.tsv").read())
print(open(f"{OUT}/cleanarm_leverage.tsv").read())
