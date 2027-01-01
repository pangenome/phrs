#!/usr/bin/env python3
"""Source Data for main Fig. 3 (fig:fig3): one sheet per panel, the values that make_fig3_contacts.R draws, and the three tables that it reads.

usage (repo root): python3 submission/scripts/source_data/make_source_data_fig3.py [INPUT_DIR] [OUT_XLSX] [TABLE_DIR]
Inputs: direction from data/audit_sources/contact3d (scripts/hic/contact_text_values.py); marginal contact-density
ratios from the reconciled lane D tables in reconciliation/lanes/D/tables:
  r2_four_map_marginal.tsv          four-map covariates-only marginal (no per-arm effect), UNIQUE 0/1/3, modes 0/1/2
  r2_resampling_draws.tsv           arm bootstrap of the six-genome 0-100 and 100-600 kb flank marginal
  r2_distance_interaction.tsv       six-genome 600-1000 kb flank marginal and its arm bootstrap
  six_poisson_variants.tsv          six-genome noXY armset marginal (0-100 and 100-600 kb)
Two sets of marginal estimates have no saved table and were computed once by adapting the lane D scripts:
  PER_MAP_MARGINAL: r2_four_map_fit.ratio_fit on each map (fix = intercept + 5 covariates, no arm indicators,
                    UNIQUE=0, read weights, modes 0/1/2); the full-model version of the same call reproduces
                    data/audit_sources/contact3d/ratio/main.tsv per-map ratios to machine precision.
  SIX_NOXY_600_1000: six_genome_poisson design (per-genome intercepts, full covariates, top/third classes, no arm
                    effects) with extra={'chrX_q','chrY_q'}, margin 3, 600-1000 kb.
No resampling interval exists for the marginal four-map ratios (low/high NA) or for the six-genome noXY fit (low/high NA).
out: submission/source_data/Source_Data_Fig3.xlsx and data/final33/fig3_contacts/{direction,ratio,near}.tsv
"""
import csv, datetime, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, "scripts/hic"); from contact_text_values import load, MAP
def log(m): print(f"[{datetime.datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}] {m}", flush=True)
D, OUT, TAB = (sys.argv[1:] + ["data/audit_sources/contact3d", "submission/source_data/Source_Data_Fig3.xlsx", "data/final33/fig3_contacts"][len(sys.argv) - 1:])
REC = "reconciliation/lanes/D/tables"
GROUP = ("all chromosome ends", "without acrocentric short arms", "also without X and Y"); Q = ("ratio", "low", "high")
V = load(D); log(f"input {D}, marginal tables {REC}, output {OUT} and {TAB}")
direction = [(m, k, V[f"n_{m}_{s}"], V[f"reads_{m}_{s}"], V[f"dir_{m}_{s}"], V[f"dirse_{m}_{s}"]) for m in MAP for s, k in (("cert", "certain"), ("one", "one chromosome explains it"))]
# Four-map marginal (covariates kept, no per-arm effect): reconciliation/lanes/D/tables/r2_four_map_marginal.tsv.
# U0 = joint extra edits >= 3; U1 = + each mate margin >= 1 (the "unambiguous arm" row); U3 = + margin >= 3 (not drawn).
MARG = pd.read_csv(f"{REC}/r2_four_map_marginal.tsv", sep="\t")
def four(unique, mode):
    r = MARG[(MARG["unique"] == unique) & (MARG["mode"] == mode) & (MARG["variant"] == "covariates_only")]
    assert len(r) == 1, (unique, mode)
    return float(r["top_coef"].iloc[0])
FOUR_U0, FOUR_U1, FOUR_U3 = ([four(u, l) for l in range(3)] for u in (0, 1, 3))
# Per-map marginal fits, computed with r2_four_map_fit.MapData(map, unique=0, weight="read") and
# ratio_fit([copy with fix[:, :6]], 3, mode, kind="sim"), modes 0/1/2 (all / no acro-p / no X/Y).
PER_MAP_MARGINAL = {
    "porec": (2.8688244691700486, 2.5940394730135945, 2.2758013432800093),
    "cifi": (4.104841498338904, 3.2224059690375415, 1.7854536940583727),
    "hg002hic": (2.163184261409612, 1.9426677585906211, 1.7173503350091044),
    "chm13": (4.472107826659009, 3.2234759246370124, 2.404279199265993),
}
ratio = [("four maps", l, FOUR_U0[l], np.nan, np.nan) for l in range(3)]
ratio += [(m, l, PER_MAP_MARGINAL[m][l], np.nan, np.nan) for m in MAP for l in range(3)]
# Six-genome flank marginal (clean arms, margin >= 3). The clean-arm armset already excludes the acrocentric short
# arms (and Xp/Yp/Yq where present), so the "without acrocentric short arms" rows equal the main clean-arm fit; the
# noXY armset additionally drops chrX_q/chrY_q.
DI = pd.read_csv(f"{REC}/r2_distance_interaction.tsv", sep="\t")
RD = pd.read_csv(f"{REC}/r2_resampling_draws.tsv", sep="\t")
SPV = pd.read_csv(f"{REC}/six_poisson_variants.tsv", sep="\t")
WIN = (("0-100kb", "0-100 kb"), ("100-600kb", "100-600 kb"), ("600-1000kb", "600-1,000 kb"))
def six_observed(wn):
    r = DI[(DI["window"] == wn) & (DI["scheme"] == "arm") & (DI["quantity"] == "top_noarm")]
    assert len(r) == 1, wn
    return float(r["observed"].iloc[0])
def six_interval(wn):
    if wn in ("0-100kb", "100-600kb"):
        x = RD[(RD["window"] == wn) & (RD["scheme"] == "arm")]["top_noarm"].dropna().to_numpy()
        assert len(x) == 200, (wn, len(x))
        return float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))
    r = DI[(DI["window"] == wn) & (DI["scheme"] == "arm") & (DI["quantity"] == "top_noarm")].iloc[0]
    return float(r["boot_lo"]), float(r["boot_hi"])
def six_noarm(armset, wn):
    r = SPV[(SPV["window"] == wn) & (SPV["armset"] == armset) & (SPV["margin"] == 3)]
    assert len(r) == 1, (armset, wn)
    return float(r["full_noarm_top_coef"].iloc[0])
SIX_NOXY_600_1000 = 1.5099965016158194
SIX_MAIN = {lab: (six_observed(w), *six_interval(w)) for w, lab in WIN}
SIX_NOACRO = dict(SIX_MAIN)
SIX_NOXY = {lab: (six_noarm("noXY", w) if w != "600-1000kb" else SIX_NOXY_600_1000, np.nan, np.nan) for w, lab in WIN}
near = [("inside the PHR", l, FOUR_U0[l], np.nan, np.nan) for l in range(3)]
near += [("inside, unambiguous arm", l, FOUR_U1[l], np.nan, np.nan) for l in range(3)]
for _, lab in WIN:
    for l, src in ((0, SIX_MAIN), (1, SIX_NOACRO), (2, SIX_NOXY)):
        val, lo, hi = src[lab]
        near.append((lab, l, val, lo, hi))
T = {"direction": pd.DataFrame(direction, columns=["map", "kind", "contacts", "reads", "same_pct", "se"]), "ratio": pd.DataFrame(ratio, columns=["map", "left_out", *Q]), "near": pd.DataFrame(near, columns=["place", "left_out", *Q])}
assert [len(t) for t in T.values()] == [8, 15, 15]
assert not T["direction"].isna().any().any() and not T["ratio"][["ratio"]].isna().any().any() and not T["near"][["ratio"]].isna().any().any()
assert T["ratio"][["low", "high"]].isna().all().all()
assert T["near"].loc[T["near"].place.isin(["inside the PHR", "inside, unambiguous arm"]), ["low", "high"]].isna().all().all()
assert T["near"].loc[(T["near"].place.isin([x[1] for x in WIN])) & (T["near"].left_out == 2), ["low", "high"]].isna().all().all()
assert T["near"].loc[(T["near"].place.isin([x[1] for x in WIN])) & (T["near"].left_out < 2), ["low", "high"]].notna().all().all()
log(f"four-map marginal U0 {FOUR_U0} U1 {FOUR_U1} U3 {FOUR_U3}")
log(f"six-genome main {SIX_MAIN}; noXY {SIX_NOXY} (noXY 600-1000 kb not in tables: {SIX_NOXY_600_1000})")
os.makedirs(TAB, exist_ok=True)
for k, t in T.items(): t.to_csv(f"{TAB}/{k}.tsv", sep="\t", index=False); log(f"wrote {TAB}/{k}.tsv, {len(t)} rows")
name = {"left_out": "chromosome ends", "ratio": "contact density ratio, most similar quarter of the pairs of arms with shared sequence against the less similar half", "low": "95% interval, low", "high": "95% interval, high", "same_pct": "contacts with the same direction (%)", "se": "standard error (percentage points)", "reads": "reads or read pairs"}
with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    for sheet, (k, t) in zip(("Fig3a", "Fig3b", "Fig3c"), T.items()):
        if "left_out" in t: t = t.assign(left_out=[GROUP[i] for i in t.left_out])
        if "map" in t: t = t.assign(map=[MAP.get(m, m) for m in t["map"]])
        t.rename(columns=name).to_excel(xw, sheet_name=sheet, index=False); log(f"sheet {sheet}: {len(t)} rows")
