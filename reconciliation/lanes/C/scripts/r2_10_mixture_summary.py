#!/usr/bin/env python3
"""Compact summary of the cis-only simulation + neutral trans mixture after applying the whole-genome
margin filter to the simulated reads, against the real clean-arm 0-100 kb maps.

Output: r2_tables/mixture_margin_summary.tsv
"""
import csv, collections
import numpy as np

L = "/home/erikg/phrs/reconciliation/lanes/C"
OUT = f"{L}/r2_tables"
counts = list(csv.DictReader(open(f"{OUT}/armpair_counts_six.tsv"), delimiter="\t"))
for r in counts:
    for k in ("armset", "raw", "m1", "m3", "m9", "xy_homolog"):
        r[k] = int(r[k])
    r["similarity"] = float(r["similarity"])
# class cuts per genome from clean arms 0-100
cuts = {}
for G in ("CHM13", "HG002"):
    sims = [r["similarity"] for r in counts if r["genome"] == G and r["armset"] == 3 and r["band"] == "0-100" and r["similarity"] > 0]
    cuts[G] = tuple(np.quantile(sims, [.5, .75]))
def cls(G, s):
    q2, q3 = cuts[G]
    return 2 if s > q3 else 1 if s > q2 else 0

# sim surviving universe per seed class counts
simap = list(csv.DictReader(open(f"{OUT}/sim_margin_armpair.tsv"), delimiter="\t"))
# unfiltered sim means
unf = [r for r in csv.DictReader(open(f"{L}/tables/armpair_real_vs_sim.tsv"), delimiter="\t") if r["armset"] == "3"]
fit = list(csv.DictReader(open(f"{OUT}/neutral_model_fit.tsv"), delimiter="\t"))

rows = []
for G in ("CHM13", "HG002"):
    real = [r for r in counts if r["genome"] == G and r["armset"] == 3 and r["band"] == "0-100" and r["xy_homolog"] == 0]
    simG = [r for r in simap if r["genome"] == G]
    unfG = [r for r in unf if r["genome"] == G]
    for m, field, sfield in ((0, "raw", "n_m0"), (1, "m1", "n_m1"), (3, "m3", "n_m3"), (9, "m9", "n_m9")):
        real_c = collections.Counter(); sim_c = collections.Counter()
        for r in real:
            real_c[cls(G, r["similarity"])] += r[field]
        for r in simG:
            sim_c[cls(G, float(r["similarity"]))] += int(r[sfield])
        sim_mean = {c: sim_c[c] / 3.0 for c in (0, 1, 2)}  # 3 seeds
        f = [x for x in fit if x["genome"] == G and x["armset"] == "3" and x["band"] == "0-100" and x["margin"] == str(m)][0]
        pred = {0: float(f["pred_low"]), 1: float(f["pred_third"]), 2: float(f["pred_top"])}
        obs_t = sum(real_c.values()); pred_t = sum(pred.values())
        rows.append(dict(genome=G, margin=m,
                         obs_total=int(obs_t),
                         obs_low_share=f"{real_c[0]/obs_t:.4f}",
                         obs_third_share=f"{real_c[1]/obs_t:.4f}",
                         obs_top_share=f"{real_c[2]/obs_t:.4f}",
                         neutral_pred_total=f"{pred_t:.1f}",
                         neutral_pred_low_share=f"{pred[0]/pred_t:.4f}",
                         neutral_pred_third_share=f"{pred[1]/pred_t:.4f}",
                         neutral_pred_top_share=f"{pred[2]/pred_t:.4f}",
                         sim_filtered_total_per_seed=f"{sum(sim_mean.values()):.1f}",
                         sim_filtered_low_share=f"{sim_mean[0]/max(sum(sim_mean.values()),1e-9):.4f}",
                         sim_filtered_third_share=f"{sim_mean[1]/max(sum(sim_mean.values()),1e-9):.4f}",
                         sim_filtered_top_share=f"{sim_mean[2]/max(sum(sim_mean.values()),1e-9):.4f}"))
with open(f"{OUT}/mixture_margin_summary.tsv", "w") as o:
    H = list(rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in rows: o.write("\t".join(str(r[h]) for h in H) + "\n")
print(open(f"{OUT}/mixture_margin_summary.tsv").read())
