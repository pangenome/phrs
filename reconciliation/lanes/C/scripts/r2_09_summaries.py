#!/usr/bin/env python3
"""Round 2 summary tables:
  (a) target pair audit (10q-4q, 1p-8p, 12q-4p) for CHM13/HG002
  (b) distance-band transfer of the neutral arm-effect model (fit 100-600 or 600-1000, predict 0-100)
  (c) compact neutral-model summary for 0-100 kb clean arms (class calibration, rho, beta, dissimilar fit)

Outputs in r2_tables/:
  target_pair_audit.tsv
  distance_band_transfer.tsv
  neutral_model_summary.tsv
"""
import collections, csv, gzip, os, re
import numpy as np
from scipy.stats import spearmanr

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
L = f"{REPO}/reconciliation/lanes/C"
OUT = f"{L}/r2_tables"
base_of = lambda c: re.match(r"^(chr[0-9XYM]+)", c).group(1)
arm_of_end = lambda e: re.match(r"^(chr[0-9XYM]+)", e).group(1) + e[-2:]

counts = list(csv.DictReader(open(f"{OUT}/armpair_counts_six.tsv"), delimiter="\t"))
for r in counts:
    for k in ("armset", "raw", "m1", "m2", "m3", "m9", "n_ends_a", "n_ends_b", "xy_homolog"):
        r[k] = int(r[k])
    r["similarity"] = float(r["similarity"])

CLASS_CUT = {}
for r in counts:
    key = (r["genome"], r["armset"], r["band"])
    if key not in CLASS_CUT:
        pos = [x["similarity"] for x in counts if (x["genome"], x["armset"], x["band"]) == key and x["similarity"] > 0]
        CLASS_CUT[key] = tuple(np.quantile(pos, [.5, .75])) if pos else (0., 0.)
def cls_of(r):
    q2, q3 = CLASS_CUT[(r["genome"], r["armset"], r["band"])]
    return 2 if r["similarity"] > q3 else 1 if r["similarity"] > q2 else 0

def fit_poisson(X, y, offset, ridge=1e-3, iters=100):
    p = X.shape[1]; b = np.zeros(p)
    b[0] = np.log(max(y.sum(), 1e-9) / max(np.exp(offset).sum(), 1e-9))
    pen = np.full(p, ridge); pen[0] = 1e-8
    for _ in range(iters):
        eta = offset + X @ b; mu = np.exp(np.clip(eta, -30, 30))
        g = X.T @ (y - mu) - pen * b
        H = (X * mu[:, None]).T @ X + np.diag(pen)
        try: step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError: step = np.linalg.lstsq(H, g, rcond=None)[0]
        cur = np.sum(y * eta - mu) - .5 * np.sum(pen * b * b); t = 1.
        while t > 1e-6:
            bn = b + t * step; etan = offset + X @ bn; mun = np.exp(np.clip(etan, -30, 30))
            new = np.sum(y * etan - mun) - .5 * np.sum(pen * bn * bn)
            if new >= cur - 1e-10: b = bn; break
            t *= .5
        if np.max(np.abs(t * step)) < 1e-7: break
    return b, np.exp(np.clip(offset + X @ b, -30, 30))

def design(arms, pairs):
    ai = {a: i for i, a in enumerate(arms)}
    X = np.zeros((len(pairs), 1 + max(len(arms) - 1, 0))); X[:, 0] = 1
    for k, (a, b) in enumerate(pairs):
        for x in (a, b):
            i = ai[x]
            if i > 0: X[k, i] += 1
    return X

# ---------------- (a) target pair audit ----------------
TARGETS = [("chr10_q", "chr4_q"), ("chr1_p", "chr8_p"), ("chr12_q", "chr4_p")]
ars = list(csv.DictReader(open(f"{L}/tables/armpair_real_vs_sim.tsv"), delimiter="\t"))
# real places margin hist per target
realhist = collections.Counter()
exm = collections.defaultdict(set)
for x in csv.DictReader(open(f"{SIM}/flank_bridge/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1": exm[x["genome"]].add(x["arm"])
for G in ("CHM13", "HG002"):
    for x in csv.DictReader(gzip.open(f"{SIM}/realdist/neighbours/{G}.places.tsv.gz", "rt"), delimiter="\t"):
        ea, eb = x["end_a"], x["end_b"]; a, b = arm_of_end(ea), arm_of_end(eb)
        if a == b or base_of(a) == base_of(b) or a in exm[G] or b in exm[G]: continue
        if not (int(x["distance_a"]) < 100000 and int(x["distance_b"]) < 100000): continue
        key = tuple(sorted((a, b)))
        if key in {tuple(sorted(t)) for t in TARGETS}:
            realhist[(G,) + key] += 1
            realhist[(G,) + key + ("min_margin", min(int(x["other_a"]), int(x["other_b"])))] += 1
            realhist[(G,) + key + ("mapq", int(x["mapq"]))] += 1

simap = {}
for r in csv.DictReader(open(f"{OUT}/sim_margin_armpair.tsv"), delimiter="\t"):
    k = (r["genome"], tuple(sorted((r["arm_a"], r["arm_b"]))))
    d = simap.setdefault(k, collections.Counter())
    d["m0"] += int(r["n_m0"]); d["m3"] += int(r["n_m3"]); d["seeds"] += 1
simfull = {(r["genome"], tuple(sorted((r["arm_a"], r["arm_b"])))): r for r in ars if r["armset"] == "3"}

trows = []
for G in ("CHM13", "HG002"):
    for a, b in TARGETS:
        key = tuple(sorted((a, b)))
        sr = simfull.get((G, key))
        sm = simap.get((G, key), collections.Counter())
        hist = {m: realhist.get((G,) + key + ("min_margin", m), 0) for m in range(10)}
        mapqs = {q: realhist.get((G,) + key + ("mapq", q), 0) for q in range(0, 60) if realhist.get((G,) + key + ("mapq", q), 0)}
        trows.append(dict(genome=G, arm_a=key[0], arm_b=key[1],
                          similarity=float(sr["Similarity"]) if sr else np.nan,
                          real_raw_exact=int(sr["real_raw_exact"]) if sr else "",
                          real_raw_margin3=int(sr["real_raw_margin3"]) if sr else "",
                          real_weighted=float(sr["real_weighted"]) if sr else np.nan,
                          sim_raw_mean_13seed=float(sr["sim_raw_mean"]) if sr else np.nan,
                          sim_weighted_mean_13seed=float(sr["sim_weighted_mean"]) if sr else np.nan,
                          sim_universe_raw_3seed_m0=sm.get("m0", 0),
                          sim_universe_raw_3seed_m3=sm.get("m3", 0),
                          real_places_exact_n=sum(hist.values()),
                          real_places_m0=hist[0], real_places_m1=hist[1], real_places_m2=hist[2],
                          real_places_m3plus=sum(hist[m] for m in range(3, 10)),
                          real_places_m9=hist[9],
                          real_places_mapq_max=max(mapqs) if mapqs else "",
                          real_places_mapq_le1=sum(v for q, v in mapqs.items() if q <= 1),
                          real_places_mapq_ge2=sum(v for q, v in mapqs.items() if q >= 2)))
with open(f"{OUT}/target_pair_audit.tsv", "w") as o:
    H = list(trows[0].keys()); o.write("\t".join(H) + "\n")
    for r in trows:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# ---------------- (b) distance-band transfer ----------------
def get(G, armset, band):
    return [r for r in counts if r["genome"] == G and r["armset"] == armset and r["band"] == band and r["xy_homolog"] == 0]

tr = []
for G in ("CHM13", "HG002", "HG00658", "NA19036", "HG02148", "HG02559"):
    for m in (0, 1, 3, 9):
        b0 = get(G, 3, "0-100")
        arms = sorted({r["arm_a"] for r in b0} | {r["arm_b"] for r in b0})
        pairs0 = [(r["arm_a"], r["arm_b"]) for r in b0]
        X0 = design(arms, pairs0)
        y0 = np.array([r["raw"] if m == 0 else r[f"m{m}"] for r in b0], float)
        off0 = np.log(np.maximum([r["n_ends_a"] * r["n_ends_b"] for r in b0], 1))
        cl0 = np.array([cls_of(r) for r in b0])
        sim0 = np.array([r["similarity"] for r in b0])
        for src in ("100-600", "600-1000"):
            bs = get(G, 3, src)
            bs_by = {(r["arm_a"], r["arm_b"]): r for r in bs}
            keep = np.array([p in bs_by for p in pairs0])
            if keep.sum() < 50: continue
            ytr = np.array([bs_by[p]["raw"] if m == 0 else bs_by[p][f"m{m}"] for p in pairs0 if p in bs_by], float)
            offtr = np.log(np.maximum([bs_by[p]["n_ends_a"] * bs_by[p]["n_ends_b"] for p in pairs0 if p in bs_by], 1))
            bhat, _ = fit_poisson(X0[keep], ytr, offtr)
            # band-neutral transfer: arm propensities are relative; no target total is used for the shape
            # comparison.  mu_raw is normalised to the observed 0-100 total only to report shares/ratios.
            b_rel = bhat.copy(); b_rel[0] = 0.0
            mu_raw = np.exp(np.clip(off0 + X0 @ b_rel, -30, 30))
            mu = mu_raw * (y0[keep].sum() / max(mu_raw[keep].sum(), 1e-9))
            b0fit, _ = fit_poisson(X0, y0, off0)
            tr.append(dict(genome=G, margin=m, fit_band=src, predict_band="0-100",
                           n_pairs=int(keep.sum()),
                           obs_total=float(y0[keep].sum()), pred_total=float(mu[keep].sum()),
                           obs_low_share=float(y0[keep][cl0[keep] == 0].sum() / max(y0[keep].sum(), 1e-9)),
                           pred_low_share=float(mu[keep][cl0[keep] == 0].sum() / max(mu[keep].sum(), 1e-9)),
                           obs_third_share=float(y0[keep][cl0[keep] == 1].sum() / max(y0[keep].sum(), 1e-9)),
                           pred_third_share=float(mu[keep][cl0[keep] == 1].sum() / max(mu[keep].sum(), 1e-9)),
                           obs_top_share=float(y0[keep][cl0[keep] == 2].sum() / max(y0[keep].sum(), 1e-9)),
                           pred_top_share=float(mu[keep][cl0[keep] == 2].sum() / max(mu[keep].sum(), 1e-9)),
                           obs_rho=float(spearmanr(sim0[keep], y0[keep])[0]),
                           pred_rho=float(spearmanr(sim0[keep], mu[keep])[0]),
                           top_low_obs=float(y0[keep][cl0[keep] == 2].sum() / max(y0[keep][cl0[keep] == 0].sum(), 1e-9)),
                           top_low_pred=float(mu[keep][cl0[keep] == 2].sum() / max(mu[keep][cl0[keep] == 0].sum(), 1e-9)),
                           top_obs_pred_ratio=float((y0[keep][cl0[keep] == 2].sum() / max(y0[keep].sum(), 1e-9)) /
                                                    max(mu[keep][cl0[keep] == 2].sum() / max(mu[keep].sum(), 1e-9), 1e-9)),
                           low_obs_pred_ratio=float((y0[keep][cl0[keep] == 0].sum() / max(y0[keep].sum(), 1e-9)) /
                                                    max(mu[keep][cl0[keep] == 0].sum() / max(mu[keep].sum(), 1e-9), 1e-9)),
                           arm_effect_rho=float(spearmanr(b0fit[1:], bhat[1:])[0])))
with open(f"{OUT}/distance_band_transfer.tsv", "w") as o:
    H = list(tr[0].keys()); o.write("\t".join(H) + "\n")
    for r in tr:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# ---------------- (c) compact neutral summary ----------------
fit = list(csv.DictReader(open(f"{OUT}/neutral_model_fit.tsv"), delimiter="\t"))
ns = []
for G in ("CHM13", "HG002", "HG00658", "NA19036", "HG02148", "HG02559"):
    for m in (0, 1, 3, 9):
        r = [x for x in fit if x["genome"] == G and x["armset"] == "3" and x["band"] == "0-100" and x["margin"] == str(m)][0]
        ns.append(dict(genome=G, margin=m, n_pairs=int(r["n_pairs"]), total_obs=float(r["total_obs"]),
                       obs_rho=float(r["obs_rho"]), pred_rho_neutral=float(r["pred_rho_neutral"]),
                       pred_rho_sim=float(r["pred_rho_sim"]),
                       beta=float(r["beta"]), beta_se=float(r["beta_se"]),
                       lr_sim=float(r["lr_sim"]), lr_class=float(r["lr_class"]),
                       obs_low=float(r["obs_low"]), pred_low=float(r["pred_low"]),
                       obs_third=float(r["obs_third"]), pred_third=float(r["pred_third"]),
                       obs_top=float(r["obs_top"]), pred_top=float(r["pred_top"]),
                       dissimilar_pred_low=float(r["dissimilar_pred_low"]),
                       dissimilar_pred_third=float(r["dissimilar_pred_third"]),
                       dissimilar_pred_top=float(r["dissimilar_pred_top"]),
                       dissimilar_ratio_top_low=float(r["dissimilar_ratio_top_low"])))
with open(f"{OUT}/neutral_model_summary.tsv", "w") as o:
    H = list(ns[0].keys()); o.write("\t".join(H) + "\n")
    for r in ns:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

print(open(f"{OUT}/target_pair_audit.tsv").read())
print(open(f"{OUT}/distance_band_transfer.tsv").read()[:3000])
