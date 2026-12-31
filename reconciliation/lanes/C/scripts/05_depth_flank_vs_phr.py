#!/usr/bin/env python3
"""Real vs simulated cis contact depth in the flank and PHR windows, per chromosome end, to test whether the
contact-free simulation's read depth (calibrated on PHR cis contacts) transfers to the 100 kb flanks.
Run with the cooler-enabled python (/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3).
Output: tables/flank_vs_phr_cis_depth.tsv
"""
import csv, os, sys
import numpy as np
import cooler

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
FB = f"{SIM}/flank_bridge"
OUT = f"{REPO}/reconciliation/lanes/C/tables"
RES = 5000
arm = lambda a: a.replace("_MATERNAL", "").replace("_PATERNAL", "")
EXM = {}
for x in csv.DictReader(open(f"{FB}/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1": EXM.setdefault(x["genome"], set()).add(x["arm"])

def cis_raw(clr, chrom, lo, hi):
    try:
        m = clr.matrix(balance=False, sparse=True).fetch(f"{chrom}:{lo}-{hi}").tocoo()
        if m.nnz == 0: return 0.0
        return float(m.data.sum())
    except Exception:
        return 0.0

rows = []
for G in ("CHM13", "HG002"):
    realp = f"/moosefs/guarracino/HPRCv2/PHR_III/HiC/{G}/hicpro_output/cool/{G}.mcool::resolutions/{RES}"
    R = cooler.Cooler(realp)
    S = {sd: cooler.Cooler(f"{FB}/step2b/{G}.{sd}/sim.mcool::resolutions/{RES}") for sd in (301, 302, 303)}
    W = list(csv.DictReader(open(f"{FB}/data_fb/{G}.windows.tsv"), delimiter="\t"))
    DOM = {d["end"]: d for d in csv.DictReader(open(f"{SIM}/{G.lower()}_null.domains.tsv"), delimiter="\t")}
    # use exact flank window from data_fb windows (edge = PHR edge); flank = 100 kb outside
    for w in W:
        e = w["end"]; c = w["chrom"]; edge = int(w["edge"]); q = w["arm"] == "q"
        lo, hi = (max(edge - 100000, 0), edge) if q else (edge, min(edge + 100000, R.chromsizes[c]))
        d = DOM.get(e)
        if d is None: continue
        plo, phi = int(d["phr_start"]), int(d["phr_end"])
        r_fl = cis_raw(R, c, lo, hi); r_ph = cis_raw(R, c, plo, phi)
        s_fl = np.mean([cis_raw(S[sd], c, lo, hi) for sd in S])
        s_ph = np.mean([cis_raw(S[sd], c, plo, phi) for sd in S])
        rows.append(dict(genome=G, end=e, arm=arm(e), clean=(arm(e) not in EXM.get(G, set())),
                         flank_real=r_fl, flank_sim=s_fl, phr_real=r_ph, phr_sim=s_ph,
                         flank_ratio_real_over_sim=(r_fl / s_fl if s_fl > 0 else np.nan),
                         phr_ratio_real_over_sim=(r_ph / s_ph if s_ph > 0 else np.nan)))
with open(f"{OUT}/flank_vs_phr_cis_depth.tsv", "w") as o:
    H = list(rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in rows:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
print(open(f"{OUT}/flank_vs_phr_cis_depth.tsv").read()[:3000])
