#!/usr/bin/env python3
"""Simple arm-pair count model comparison (Poisson, raw exact-window counts):
  A artifact-only: mu_ij = alpha * A_ij (A = mean simulated raw counts per seed)
  G similarity-only: mu_ij = exposure_ij * exp(b0 + b1*S_ij)
  M mixed: mu_ij = alpha*A_ij + exposure_ij * exp(b0 + b1*S_ij)
Exposure = number of haplotype end pairs of the arm pair (combos); documented as a coarse exposure, no arm effects.
Also reports Spearman of the raw-count residual after total-ratio scaling of A with S.
Output: tables/simple_mixture_models.tsv
"""
import collections, csv, itertools, os
import numpy as np
from scipy.optimize import minimize
from scipy.stats import spearmanr

REPO = "/home/erikg/phrs"; FB = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/flank_bridge"
OUT = f"{REPO}/reconciliation/lanes/C/tables"
arm = lambda a: a.replace("_MATERNAL", "").replace("_PATERNAL", "")
rows = list(csv.DictReader(open(f"{OUT}/armpair_real_vs_sim.tsv"), delimiter="\t"))
# exposure combos from windows and armsets
EXM = collections.defaultdict(set)
for x in csv.DictReader(open(f"{FB}/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1": EXM[x["genome"]].add(x["arm"])
combos_by = {}
for G in ("CHM13", "HG002"):
    W = list(csv.DictReader(open(f"{FB}/data_fb/{G}.windows.tsv"), delimiter="\t"))
    labels = [w["end"] for w in W]
    for armset in (0, 3):
        A = sorted({arm(a) for a in labels if arm(a) not in EXM[G]} if armset == 3 else {arm(a) for a in labels})
        cnt = collections.Counter(arm(a) for a in labels)
        for a in A:
            for b in A:
                if a < b: combos_by[(G, armset, a, b)] = cnt[a] * cnt[b]

def nll_pois(y, mu):
    mu = np.maximum(mu, 1e-12)
    return float((mu - y * np.log(mu)).sum())  # plus constant

out = []
for G in ("CHM13", "HG002"):
    for armset in (0, 3):
        sub = [r for r in rows if r["genome"] == G and r["armset"] == str(armset)]
        y = np.array([int(r["real_raw_exact"]) for r in sub], float)
        A = np.array([float(r["sim_raw_mean"]) for r in sub])
        S = np.array([float(r["Similarity"]) for r in sub])
        e = np.array([combos_by[(G, armset, r["arm_a"], r["arm_b"])] for r in sub], float)
        # artifact-only alpha (MLE for Poisson with offset A)
        alpha = y.sum() / max(A.sum(), 1e-12)
        muA = alpha * A
        llA = -nll_pois(y, muA)
        # G only and M via minimize
        def fit(fun, x0):
            res = minimize(fun, x0, method="Nelder-Mead", options={"maxiter": 20000, "xatol": 1e-6, "fatol": 1e-6})
            return res.x, res.fun
        def fG(x):
            b0, b1 = x; return nll_pois(y, e * np.exp(b0 + b1 * S))
        xg, ng = fit(fG, [np.log(max(y.sum() / e.sum(), 1e-9)), 0.0])
        llG = -ng
        def fM(x):
            a, b0, b1 = x; a = max(a, 0)
            return nll_pois(y, a * A + e * np.exp(b0 + b1 * S))
        xm, nm = fit(fM, [alpha, xg[0], xg[1]])
        llM = -nm
        # dispersion of A and M
        dispA = ((y - muA) ** 2 / np.maximum(muA, 1e-9)).mean()
        muM = max(xm[0], 0) * A + e * np.exp(xm[1] + xm[2] * S)
        dispM = ((y - muM) ** 2 / np.maximum(muM, 1e-9)).mean()
        # Spearman residual raw counts vs S
        rres = y - alpha * A
        rho_res = spearmanr(S, rres)[0]
        out.append(dict(genome=G, armset=armset, n_arm_pairs=len(y),
                        alpha_ratio=y.sum() / A.sum(),
                        ll_A=llA, k_A=1, aic_A=2 * 1 - 2 * llA, disp_A=dispA,
                        ll_G=llG, k_G=2, aic_G=2 * 2 - 2 * llG, b1_G=xg[1],
                        ll_M=llM, k_M=3, aic_M=2 * 3 - 2 * llM, b1_M=xm[2], alpha_M=xm[0], disp_M=dispM,
                        rho_raw_resid_similarity=rho_res))
with open(f"{OUT}/simple_mixture_models.tsv", "w") as o:
    H = list(out[0].keys()); o.write("\t".join(H) + "\n")
    for r in out: o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
print(open(f"{OUT}/simple_mixture_models.tsv").read())
