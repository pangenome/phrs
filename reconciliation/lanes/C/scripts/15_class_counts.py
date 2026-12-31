#!/usr/bin/env python3
"""Raw and weighted arm-pair contact counts by similarity class (low/third/top, as in fb_exact_more.py) for
real vs contact-free simulated exact-window contacts. Output: tables/class_counts_real_vs_sim.tsv
"""
import csv, glob, collections
import numpy as np
from scipy.stats import spearmanr
OUT = "/home/erikg/phrs/reconciliation/lanes/C/tables"
rows = list(csv.DictReader(open(f"{OUT}/armpair_real_vs_sim.tsv"), delimiter="\t"))
# per-seed raw sums are needed for sd: read sim_armpairs files
simraw = collections.defaultdict(list); simw = collections.defaultdict(list)
for f in glob.glob(f"{OUT}/sim_armpairs/*.tsv"):
    for r in csv.DictReader(open(f), delimiter="\t"):
        k = (r["genome"], int(r["armset"]), r["arm_a"], r["arm_b"])
        simraw[k].append(int(r["raw_pairs"])); simw[k].append(float(r["weighted"]))
out = []
for g in ("CHM13", "HG002"):
    for armset in (0, 3):
        sub = [r for r in rows if r["genome"] == g and r["armset"] == str(armset)]
        simvals = np.array([float(r["Similarity"]) for r in sub])
        pos = simvals[simvals > 0]; q2, q3 = np.quantile(pos, [0.5, 0.75])
        cls = np.where(simvals > q3, 2, np.where(simvals > q2, 1, 0))
        for c, name in ((0, "low"), (1, "third"), (2, "top")):
            idx = np.nonzero(cls == c)[0]
            rr = np.array([float(sub[i]["real_raw_exact"]) for i in idx])
            rw = np.array([float(sub[i]["real_weighted"]) for i in idx])
            sr_per = [simraw[(g, armset, sub[i]["arm_a"], sub[i]["arm_b"])] for i in idx]
            sw_per = [simw[(g, armset, sub[i]["arm_a"], sub[i]["arm_b"])] for i in idx]
            sr = np.array([np.sum(x) for x in zip(*sr_per)]) if sr_per else np.array([0.0])
            sw = np.array([np.sum(x) for x in zip(*sw_per)]) if sw_per else np.array([0.0])
            out.append(dict(genome=g, armset=armset, cls=name, n_arm_pairs=len(idx),
                            q2=float(q2), q3=float(q3),
                            real_raw=int(rr.sum()), sim_raw_mean=float(sr.mean()), sim_raw_sd=float(sr.std(ddof=1)) if len(sr) > 1 else np.nan,
                            real_weighted=float(rw.sum()), sim_weighted_mean=float(sw.mean()),
                            sim_weighted_sd=float(sw.std(ddof=1)) if len(sw) > 1 else np.nan,
                            raw_ratio=(float(rr.sum()) / float(sr.mean()) if sr.mean() > 0 else np.nan),
                            weighted_ratio=(float(rw.sum()) / float(sw.mean()) if sw.mean() > 0 else np.nan)))
        # arm-pair level correlation across all pairs
        rw = np.array([float(r["real_weighted"]) for r in sub]); sw = np.array([float(r["sim_weighted_mean"]) for r in sub])
        rr = np.array([float(r["real_raw_exact"]) for r in sub]); sra = np.array([float(r["sim_raw_mean"]) for r in sub])
        out.append(dict(genome=g, armset=armset, cls="ALL", n_arm_pairs=len(sub), q2=float(q2), q3=float(q3),
                        real_raw=int(rr.sum()), sim_raw_mean=float(sra.sum()), sim_raw_sd=np.nan,
                        real_weighted=float(rw.sum()), sim_weighted_mean=float(sw.sum()), sim_weighted_sd=np.nan,
                        raw_ratio=float(rr.sum() / sra.sum()) if sra.sum() > 0 else np.nan,
                        weighted_ratio=float(rw.sum() / sw.sum()) if sw.sum() > 0 else np.nan))
with open(f"{OUT}/class_counts_real_vs_sim.tsv", "w") as o:
    H = list(out[0].keys()); o.write("\t".join(H) + "\n")
    for r in out: o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
print(open(f"{OUT}/class_counts_real_vs_sim.tsv").read())
