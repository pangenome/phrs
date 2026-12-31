#!/usr/bin/env python3
"""Aggregate the 13 contact-free simulations per genome and compare them with the real exact-window
arm-pair matrices: absolute counts, weighted counts, per-arm totals, residual Mantel after artifact subtraction.
Also aggregates the MAPQ filter response of the simulations."""
import csv, glob, collections, itertools
import numpy as np
from scipy.stats import spearmanr

REPO = "/home/erikg/phrs"
OUT = f"{REPO}/reconciliation/lanes/C/tables"
DIST = f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
rowsd = list(csv.reader(open(DIST), delimiter="\t"))
cols = [c for c in rowsd[0] if c]
D = {(x[0], c): float(v) for x in rowsd[1:] for c, v in zip(cols, x[1:])}
chrom = lambda a: a.rsplit("_", 1)[0]

# ---------- real per arm pair ----------
real = {}
for r in csv.DictReader(open(f"{OUT}/real_exact_pairs_armpair.tsv"), delimiter="\t"):
    real[(r["genome"], int(r["armset"]), r["arm_a"], r["arm_b"])] = dict(
        raw_exact=int(r["raw_exact"]), raw_margin3=int(r["raw_margin3"]), weighted=float(r["weighted_exact"]))

# ---------- sim per arm pair: average over seeds ----------
simraw = collections.defaultdict(list); simw = collections.defaultdict(list); simraw2 = collections.defaultdict(list); simw2 = collections.defaultdict(list)
seeds = {}
for f in sorted(glob.glob(f"{OUT}/sim_armpairs/*.tsv")):
    for r in csv.DictReader(open(f), delimiter="\t"):
        key = (r["genome"], int(r["armset"]), r["arm_a"], r["arm_b"])
        simraw[key].append(int(r["raw_pairs"])); simw[key].append(float(r["weighted"]))
        simraw2[key].append(int(r["raw_mapq2"])); simw2[key].append(float(r["weighted_mapq2"]))
        seeds.setdefault(r["genome"], set()).add(r["seed"])

with open(f"{OUT}/armpair_real_vs_sim.tsv", "w") as o:
    H = ["genome", "armset", "arm_a", "arm_b", "Similarity", "real_raw_exact", "real_raw_margin3", "real_weighted",
         "sim_raw_mean", "sim_raw_sd", "sim_weighted_mean", "sim_weighted_sd", "sim_raw_mapq2_mean",
         "sim_weighted_mapq2_mean", "real_over_sim_weighted", "n_seeds"]
    o.write("\t".join(H) + "\n")
    for key in sorted(real):
        g, a, x, y = key
        rw = real[key]
        sim_list = simw.get(key, [])
        mr = float(np.mean(sim_list)) if sim_list else np.nan
        sr = float(np.std(sim_list, ddof=1)) if len(sim_list) > 1 else np.nan
        sraw = simraw.get(key, [])
        o.write("\t".join(map(str, [
            g, a, x, y, f"{1.0 - D[(x, y)]:.6g}", rw["raw_exact"], rw["raw_margin3"], f"{rw['weighted']:.8g}",
            f"{np.mean(sraw):.4f}", f"{np.std(sraw, ddof=1):.4f}", f"{mr:.8g}", f"{sr:.8g}",
            f"{np.mean(simraw2.get(key, [np.nan])):.4f}", f"{np.mean(simw2.get(key, [np.nan])):.8g}",
            f"{rw['weighted'] / mr if mr and mr > 0 else np.nan:.4g}", len(sim_list)])) + "\n")

# ---------- residual Mantel of real - alpha*sim ----------
res_rows = []
for g in ("CHM13", "HG002"):
    for armset in (0, 3):
        keys = [k for k in real if k[0] == g and k[1] == armset]
        x = np.array([1.0 - D[(k[2], k[3])] for k in keys])
        r = np.array([real[k]["weighted"] for k in keys])
        sm = np.array([np.mean(simw[k]) if k in simw else np.nan for k in keys])
        ok = ~np.isnan(sm)
        alpha = r[ok].sum() / sm[ok].sum() if sm[ok].sum() > 0 else np.nan
        resid = r.copy(); resid[ok] = r[ok] - alpha * sm[ok]
        rho_raw = spearmanr(x, r)[0]
        rho_sim_space = spearmanr(x[ok], sm[ok])[0]
        rho_res = spearmanr(x, resid)[0]
        # arm-bootstrap CI of residual rho (resample arms, recompute residual scaling with alpha fixed)
        arms = sorted({k[2] for k in keys} | {k[3] for k in keys})
        idx_of = {a: i for i, a in enumerate(arms)}
        rng = np.random.default_rng(20261231)
        boots = []
        rr = np.array([r[i] for i in range(len(keys))])
        for _ in range(2000):
            draw = rng.integers(0, len(arms), len(arms))
            keep = set(draw.tolist())
            m = np.array([idx_of[k[2]] in keep and idx_of[k[3]] in keep for k in keys])
            if m.sum() > 5:
                boots.append(spearmanr(x[m], resid[m])[0])
        res_rows.append(dict(genome=g, armset=armset, n_arm_pairs=len(keys),
                             real_total_weight=float(r.sum()), sim_total_weight_mean=float(np.nansum(sm)),
                             alpha=alpha, rho_real=rho_raw, rho_sim_mean=rho_sim_space, rho_residual=rho_res,
                             resid_boot_lo=float(np.nanpercentile(boots, 2.5)), resid_boot_hi=float(np.nanpercentile(boots, 97.5)),
                             n_pairs_resid_gt0=int((resid > 0).sum())))
with open(f"{OUT}/artifact_residual_mantel.tsv", "w") as o:
    H = list(res_rows[0].keys())
    o.write("\t".join(H) + "\n")
    for row in res_rows:
        o.write("\t".join(f"{row[h]:.6g}" if isinstance(row[h], float) else str(row[h]) for h in H) + "\n")

# ---------- per-arm totals ----------
arm_rows = []
for g in ("CHM13", "HG002"):
    for armset in (0, 3):
        keys = [k for k in real if k[0] == g and k[1] == armset]
        arms = sorted({k[2] for k in keys} | {k[3] for k in keys})
        for a in arms:
            rk = [k for k in keys if k[2] == a or k[3] == a]
            rr = sum(real[k]["weighted"] for k in rk)
            rm = sum(real[k]["raw_exact"] for k in rk)
            sm = sum(np.mean(simw[k]) if k in simw else 0 for k in rk)
            smraw = sum(np.mean(simraw[k]) if k in simraw else 0 for k in rk)
            arm_rows.append(dict(genome=g, armset=armset, arm=a, real_weighted=rr, real_raw=rm,
                                 sim_weighted_mean=sm, sim_raw_mean=smraw,
                                 ratio=rr / sm if sm > 0 else np.nan))
with open(f"{OUT}/arm_totals_real_vs_sim.tsv", "w") as o:
    H = list(arm_rows[0].keys()); o.write("\t".join(H) + "\n")
    for row in arm_rows:
        o.write("\t".join(f"{row[h]:.6g}" if isinstance(row[h], float) else str(row[h]) for h in H) + "\n")

# ---------- MAPQ filter response aggregate ----------
agg = []
for f in sorted(glob.glob(f"{OUT}/sim_exact_series/*.tsv")):
    agg += list(csv.DictReader(open(f), delimiter="\t"))
with open(f"{OUT}/sim_exact_aggregate.tsv", "w") as o:
    H = ["genome", "armset", "mapq", "n_seeds", "rho_mean", "rho_sd", "rho_min", "rho_max",
         "pairs_mean", "pairs_weight_mean", "n_seeds_with_pairs"]
    o.write("\t".join(H) + "\n")
    for g in ("CHM13", "HG002"):
        for armset in ("0", "3"):
            for mq in ("all", ">=1", ">=2", ">=3", ">=5", ">=10", ">=20"):
                sub = [r for r in agg if r["genome"] == g and r["armset"] == armset and r["mapq"] == mq]
                if not sub: continue
                rhos = np.array([float(r["rho"]) for r in sub])
                p = np.array([int(r["pairs"]) for r in sub]); pw = np.array([int(r["pairs_weight"]) for r in sub])
                o.write("\t".join(map(str, [g, armset, mq, len(sub),
                    f"{np.nanmean(rhos):.6g}", f"{np.nanstd(rhos, ddof=1):.6g}", f"{np.nanmin(rhos):.6g}", f"{np.nanmax(rhos):.6g}",
                    f"{p.mean():.2f}", f"{pw.mean():.2f}", int((pw > 0).sum())])) + "\n")

print(open(f"{OUT}/artifact_residual_mantel.tsv").read())
print(open(f"{OUT}/sim_exact_aggregate.tsv").read())
