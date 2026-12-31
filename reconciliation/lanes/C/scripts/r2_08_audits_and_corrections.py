#!/usr/bin/env python3
"""Round 2 audits:
  (1) PHR ratio reconciliation: main.tsv (joint extra_edits >= 3) vs more.tsv UNIQUE=1/3
      (per-mate alternative-placement margins) vs inter.tsv (interior-only alternatives).
  (2) Planted-contact denominator labels (pre/post genome search) and the unconditional
      margin-1 lower bound; rule contrast extra_edits>=3 vs margin>=3 on planted Hi-C.
  (3) Small corrections to round-1 report statements (sim-zero raw shares, clean-arm sim means,
      end-only check tables, repeated truth-class MAPQ columns).

Outputs in r2_tables/:
  phr_ratio_reconciliation.tsv
  planted_denominator_labels.tsv
  planted_rule_contrast.tsv
  report_corrections.tsv
"""
import csv, glob, os
import numpy as np

REPO = "/home/erikg/phrs"
L = f"{REPO}/reconciliation/lanes/C"
OUT = f"{L}/r2_tables"
AUD = f"{REPO}/data/audit_sources/contact3d/ratio"

def load_long(fn):
    D = {}
    for l in open(fn):
        f = l.rstrip("\n").split("\t")
        if len(f) < 7: continue
        D[(f[0], f[1], f[2], f[3], f[4], f[5])] = f[6]
    return D

main = load_long(f"{AUD}/main.tsv")
more = load_long(f"{AUD}/more.tsv")
inter = load_long(f"{AUD}/inter.tsv")
extra = load_long(f"{AUD}/extra.tsv")

GRP = "porec+cifi+hg002hic+chm13"
univ_name = {"0": "all_arms", "1": "no_acrocentric_p", "2": "no_acrocentric_p_no_XY"}
rules = [("joint_extra_edits>=3", main, "-"),
         ("plus_own_arm_better_margin>=1", more, "UNIQUE=1"),
         ("plus_margin>=3", more, "UNIQUE=3")]
ratio_rows = []
for rname, D, opt in rules:
    for u in ("0", "1", "2"):
        def g(metric):
            return D.get((GRP, "3", u, "read", opt, metric), "")
        ratio_rows.append(dict(selection=rname, universe=univ_name[u], universe_code=u,
                               ratio=g("sim_ratio"), low=g("sim_low"), high=g("sim_high"),
                               se=g("sim_se"), pairs=g("pairs"), arms=g("sim_arms"),
                               source=("main.tsv" if D is main else "more.tsv"),
                               option=opt, extra_edits_cut="3", metric_unit="read"))
# also 9-extra-edit joint rule
for u in ("0", "1", "2"):
    def g(metric): return main.get((GRP, "9", u, "read", "-", metric), "")
    ratio_rows.append(dict(selection="joint_extra_edits>=9", universe=univ_name[u], universe_code=u,
                           ratio=g("sim_ratio"), low=g("sim_low"), high=g("sim_high"),
                           se=g("sim_se"), pairs=g("pairs"), arms=g("sim_arms"),
                           source="main.tsv", option="-", extra_edits_cut="9", metric_unit="read"))

# interior-only comparison (inter.tsv)
for rname, opt in (("interior_extra_edits>=3_UNIQUE=0", "UNIQUE=0"),
                   ("interior_margin>=1_UNIQUE=1", "UNIQUE=1"),
                   ("interior_margin>=3_UNIQUE=3", "UNIQUE=3")):
    for u in ("0", "1", "2"):
        def g(metric): return inter.get((GRP, "3", u, "read", opt, metric), "")
        ratio_rows.append(dict(selection=rname, universe=univ_name[u], universe_code=u,
                               ratio=g("sim_ratio"), low=g("sim_low"), high=g("sim_high"),
                               se=g("sim_se"), pairs=g("pairs"), arms=g("sim_arms"),
                               source="inter.tsv", option=opt, extra_edits_cut="3",
                               metric_unit="read"))
with open(f"{OUT}/phr_ratio_reconciliation.tsv", "w") as o:
    H = list(ratio_rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in ratio_rows: o.write("\t".join(str(r[h]) for h in H) + "\n")

# ---------- planted denominator labels ----------
den = list(csv.DictReader(open(f"{L}/tables/planted_denominators.tsv"), delimiter="\t"))
pr = list(csv.DictReader(open(f"{L}/tables/planted_recomputed.tsv"), delimiter="\t"))
lab = []
for d in den:
    name = d["set"]
    ed10 = int(d["ed10_true"])
    p0 = [x for x in pr if x["set"] == name and x["margin"] == "0"][0]
    Ctrue = int(p0["kept_true"]); Cfalse = int(p0["kept_false"])
    unsearched_true = ed10 - Ctrue
    row = dict(set=name, genome=d["genome"], tech=d["tech"],
               total_simulated=int(d["total_simulated"]),
               planted_trans=int(d["planted_trans"]),
               background_cis_pairs=int(d["background_pairs"]),
               post_hicpro_contacts=int(d["contacts"]),
               own_edits_le10_contacts=int(d["ed10"]),
               own_edits_le10_true=ed10,
               own_edits_le10_false=int(d["ed10_false"]),
               own_edits_gt10_contacts=int(d["contacts"]) - int(d["ed10"]),
               post_genome_search_extra_edits_ge3_contacts=int(d["ed10_extra_ge3"]),
               post_genome_search_extra_edits_ge3_true=int(d["ed10_extra_ge3_true"]),
               post_genome_search_extra_edits_ge3_false=int(d["ed10_extra_ge3_false"]),
               other_a_b_present_all_own_edits=int(d["other_present_all"]),
               searched_C_universe=Ctrue + Cfalse,
               searched_C_true=Ctrue,
               searched_C_false=Cfalse,
               own_edits_le10_true_not_searched=unsearched_true)
    for m in (1, 2, 3, 9):
        p = [x for x in pr if x["set"] == name and x["margin"] == str(m)][0]
        kt = int(p["kept_true"]); kf = int(p["kept_false"])
        row[f"kept_true_m{m}"] = kt
        row[f"kept_false_m{m}"] = kf
        row[f"accuracy_m{m}"] = kt / (kt + kf) if kt + kf else np.nan
        row[f"lost_true_conditional_C_m{m}"] = 1 - kt / Ctrue if Ctrue else np.nan
        row[f"lost_true_worstcase_all_ed10_m{m}"] = 1 - kt / ed10 if ed10 else np.nan
        row[f"lost_true_hypothetical_all_unsearched_survive_m{m}"] = (Ctrue - kt) / ed10 if ed10 else np.nan
    lab.append(row)
with open(f"{OUT}/planted_denominator_labels.tsv", "w") as o:
    H = list(lab[0].keys()); o.write("\t".join(H) + "\n")
    for r in lab:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# ---------- rule contrast ----------
contrast = []
for d in den:
    name = d["set"]
    e3 = [x for x in pr if x["set"] == name + " [extra_edits]" and x["margin"] == "3"][0]
    mg3 = [x for x in pr if x["set"] == name and x["margin"] == "3"][0]
    mg1 = [x for x in pr if x["set"] == name and x["margin"] == "1"][0]
    for label, x in (("joint_extra_edits>=3 (own<=10, searched)", e3),
                     ("min_per_mate_margin>=1 (searched C)", mg1),
                     ("min_per_mate_margin>=3 (searched C)", mg3)):
        kt, kf = int(x["kept_true"]), int(x["kept_false"])
        contrast.append(dict(set=name, rule=label, kept_true=kt, kept_false=kf,
                             accuracy=kt / (kt + kf) if kt + kf else np.nan,
                             own_edits_le10_true=int(d["ed10_true"]),
                             kept_true_share_all_ed10=kt / int(d["ed10_true"]) if int(d["ed10_true"]) else np.nan))
with open(f"{OUT}/planted_rule_contrast.tsv", "w") as o:
    H = list(contrast[0].keys()); o.write("\t".join(H) + "\n")
    for r in contrast:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# ---------- corrections ----------
corr = []
# raw sim-zero shares
ar = [r for r in csv.DictReader(open(f"{L}/tables/armpair_real_vs_sim.tsv"), delimiter="\t") if r["armset"] == "3"]
for G in ("CHM13", "HG002"):
    sub = [r for r in ar if r["genome"] == G]
    rt = sum(float(r["real_raw_exact"]) for r in sub)
    rp = sum(float(r["real_raw_exact"]) for r in sub if float(r["sim_raw_mean"]) > 0)
    wt = sum(float(r["real_weighted"]) for r in sub)
    wp = sum(float(r["real_weighted"]) for r in sub if float(r["sim_weighted_mean"]) > 1e-15)
    corr.append(dict(claim="raw share of real pairs on simulation-zero clean-arm pairs",
                     round1_value=("47.1%" if G == "CHM13" else "27.4%"),
                     corrected_value=f"{100*(1-rp/rt):.2f}%",
                     note=(f"round1 quoted the simulation-positive share (raw): {100*rp/rt:.2f}%; "
                           f"balanced-weight zero share {100*(1-wp/wt):.2f}% is unchanged"),
                     genome=G))
# clean-arm sim means (already in thin13_comparison)
th = list(csv.DictReader(open(f"{L}/tables/thin13_comparison.tsv"), delimiter="\t"))
for r in th:
    corr.append(dict(claim="clean-arm simulation Mantel mean vs real-thinned mean",
                     round1_value=("0.13-0.18 vs 0.13-0.16" if r["genome"] == "CHM13" else "0.13-0.16 vs 0.13-0.16"),
                     corrected_value=f"sim {float(r['sim_rho_mean']):.4f}+-{float(r['sim_rho_sd']):.4f}; "
                                     f"real-thinned {float(r['real_thin_mean_of_means']):.4f}",
                     note="round1 quoted all-arm values for clean arms; round2 report uses clean-arm values",
                     genome=r["genome"]))
# end-only .check vs whole-genome .wgh
for fn in ("chm13sim31.check.tsv", "hg002hicsim31.check.tsv"):
    p = f"/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/realdist/contact_reads/{fn}"
    n = whole = 0
    if os.path.exists(p):
        for x in csv.DictReader(open(p), delimiter="\t"):
            n += 1
            oe = x.get("one_end", "")
            if oe and "_" not in oe and oe.startswith("chr"): whole += 1
    corr.append(dict(claim="zero whole-chromosome one_end alternatives in simulations",
                     round1_value="simulated check tables show zero whole-chromosome one_end",
                     corrected_value=f"{fn}: {n} rows, {whole} whole-chromosome one_end values",
                     note="end-only check tables cannot report a whole-chromosome alternative; category is unsupported, not measured",
                     genome=("CHM13" if "chm13" in fn else "HG002")))
# truth class count columns repeated across MAPQ
nvar = 0; ntot = 0
for f in sorted(glob.glob(f"{L}/tables/sim_exact_series/*.tsv")):
    R = list(csv.DictReader(open(f), delimiter="\t"))
    for armset in ("0", "3"):
        sub = [r for r in R if r["armset"] == armset]
        vals = {(r["false_low"], r["false_third"], r["false_top"], r["true_low"], r["true_third"], r["true_top"]) for r in sub}
        ntot += 1
        if len(vals) > 1: nvar += 1
corr.append(dict(claim="02_sim_exact.py truth-class counts vary by MAPQ threshold",
                 round1_value="columns reported per MAPQ row",
                 corrected_value=f"{nvar}/{ntot} files/armsets vary; counts are unfiltered (accumulated outside the MAPQ loop)",
                 note="do not read false_*/true_* columns of sim_exact_series as MAPQ-filtered",
                 genome="both"))

with open(f"{OUT}/report_corrections.tsv", "w") as o:
    H = ["claim", "round1_value", "corrected_value", "note", "genome"]
    o.write("\t".join(H) + "\n")
    for r in corr: o.write("\t".join(str(r.get(h, "")) for h in H) + "\n")

print("== phr_ratio_reconciliation")
for r in ratio_rows:
    if r["selection"] in ("joint_extra_edits>=3", "plus_own_arm_better_margin>=1", "plus_margin>=3"):
        print(r["selection"], r["universe"], r["ratio"], r["low"], r["high"])
print("== planted denominator labels")
print(open(f"{OUT}/planted_denominator_labels.tsv").read())
print("== planted rule contrast")
print(open(f"{OUT}/planted_rule_contrast.tsv").read())
print("== corrections")
print(open(f"{OUT}/report_corrections.tsv").read())
