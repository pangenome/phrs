#!/usr/bin/env python3
"""Assemble small summary tables: recomputation vs stored planted table, PHR-window calibration totals,
and a headline real-vs-simulation summary."""
import csv, glob
import numpy as np

OUT = "/home/erikg/phrs/reconciliation/lanes/C/tables"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
FB = f"{SIM}/flank_bridge"

# 1. planted recomputed vs stored
stored = list(csv.DictReader(open(f"{FB}/tables/step4b_margin_other.tsv"), delimiter="\t"))
rec = list(csv.DictReader(open(f"{OUT}/planted_recomputed.tsv"), delimiter="\t"))
rows = []
for s in stored:
    r = next((x for x in rec if x["set"] == s["set"] and x["margin"] == s["margin"] and "[extra_edits]" not in x["set"]), None)
    if not r: continue
    rows.append(dict(set=s["set"], margin=s["margin"], stored_true=s["true"], stored_false=s["false"],
                     recomputed_true=r["kept_true"] if s["margin"] == "0" else "",
                     stored_kept_true=s["kept_true"], recomputed_kept_true=r["kept_true"],
                     stored_kept_false=s["kept_false"], recomputed_kept_false=r["kept_false"],
                     stored_accuracy=s["accuracy"], recomputed_accuracy=f"{float(r['accuracy']):.6g}",
                     stored_lost=s["lost_true_share"], recomputed_lost_C=f"{float(r['lost_true_share_Cuniverse']):.6g}",
                     recomputed_lost_all_ed10=f"{float(r['lost_true_share_all_ed10']):.6g}"))
with open(f"{OUT}/planted_vs_stored.tsv", "w") as o:
    H = list(rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in rows: o.write("\t".join(str(r[h]) for h in H) + "\n")

# 2. PHR-window calibration summary from calib_real.pairs.tsv
rows = []
for G in ("HG002", "CHM13"):
    p = f"{SIM}/realdist/twin_{G}_11/calib_real.pairs.tsv"
    rr = list(csv.DictReader(open(p), delimiter="\t"))
    obs = sum(int(r["observed"]) for r in rr); sim_art = sum(int(r["sim_artefact"]) for r in rr)
    elo = sum(float(r["expected_lo"]) for r in rr); ehi = sum(float(r["expected_hi"]) for r in rr)
    rows.append(dict(genome=G, end_pairs=len(rr), observed_total=obs, sim_artefact_total=sim_art,
                     expected_lo_total=elo, expected_hi_total=ehi,
                     sim_over_observed=sim_art / obs, expected_hi_over_observed=ehi / obs,
                     pairs_with_sim_artefact=sum(int(r["sim_artefact"]) > 0 for r in rr),
                     pairs_expected_hi_ge_observed=sum(float(r["expected_hi"]) >= int(r["observed"]) for r in rr)))
with open(f"{OUT}/phr_calibration_summary.tsv", "w") as o:
    H = list(rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in rows: o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# 3. headline real vs simulation summary
agg = list(csv.DictReader(open(f"{OUT}/sim_exact_aggregate.tsv"), delimiter="\t"))
res = list(csv.DictReader(open(f"{OUT}/artifact_residual_mantel.tsv"), delimiter="\t"))
real = {(r["genome"], int(r["armset"]), r["step"]): r for r in csv.DictReader(open(f"{OUT}/real_exact_series_50k.tsv"), delimiter="\t")}
rows = []
for G in ("CHM13", "HG002"):
    for armset, label in ((0, "all_arms"), (3, "clean_arms")):
        r_all = real[(G, armset, "ex_all")]
        a = next(x for x in agg if x["genome"] == G and x["armset"] == str(armset) and x["mapq"] == "all")
        rr = next(x for x in res if x["genome"] == G and x["armset"] == str(armset))
        rows.append(dict(genome=G, armset=label,
                         real_pairs_weight=int(r_all["pairs_weight"]), real_rho=float(r_all["rho"]),
                         sim_pairs_weight_mean=float(a["pairs_weight_mean"]), sim_rho_mean=float(a["rho_mean"]),
                         sim_rho_sd=float(a["rho_sd"]), sim_rho_pooled=float(rr["rho_sim_mean"]),
                         real_over_sim_weight=float(r_all["pairs_weight"]) / float(a["pairs_weight_mean"]),
                         residual_rho=float(rr["rho_residual"]), residual_boot_lo=float(rr["resid_boot_lo"]),
                         residual_boot_hi=float(rr["resid_boot_hi"])))
with open(f"{OUT}/headline_summary.tsv", "w") as o:
    H = list(rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in rows: o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
print(open(f"{OUT}/planted_vs_stored.tsv").read())
print(open(f"{OUT}/phr_calibration_summary.tsv").read())
print(open(f"{OUT}/headline_summary.tsv").read())
