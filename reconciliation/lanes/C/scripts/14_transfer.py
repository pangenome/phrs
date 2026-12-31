#!/usr/bin/env python3
"""Compare the planted-contact margin filter calibration with the real flank exact-window filter response.
Output: tables/margin_transfer.tsv
"""
import csv, collections
OUT = "/home/erikg/phrs/reconciliation/lanes/C/tables"
real = list(csv.DictReader(open(f"{OUT}/real_exact_series_50k.tsv"), delimiter="\t"))
pl = list(csv.DictReader(open(f"{OUT}/planted_recomputed.tsv"), delimiter="\t"))
pl_den = list(csv.DictReader(open(f"{OUT}/planted_denominators.tsv"), delimiter="\t"))
out = []
for G in ("CHM13", "HG002"):
    for armset in ("0", "3"):
        rr = {r["step"]: r for r in real if r["genome"] == G and r["armset"] == armset}
        base = float(rr["ex_all"]["pairs_weight"])
        for m in ("1", "2", "3", "9"):
            r = rr[f"ex_margin{m}"]
            out.append(dict(source="real_flank_exact", set=f"{G} armset{armset}", universe="weighted exact pairs",
                            margin=m, kept_fraction=float(r["pairs_weight"]) / base,
                            kept_unweighted_fraction=float(r["pairs_step"]) / float(rr["ex_all"]["pairs_step"]),
                            rho=float(r["rho"])))
for setname in ("Hi-C HG002", "Hi-C CHM13", "Pore-C", "CiFi"):
    d = next(x for x in pl_den if x["set"] == setname)
    rows = [r for r in pl if r["set"] == setname]
    m0 = next(r for r in rows if r["margin"] == "0")
    tot_true_C = int(m0["kept_true"])
    tot_true_all = int(d["ed10_true"])
    for m in ("1", "2", "3", "9"):
        r = next(x for x in rows if x["margin"] == m)
        kt = int(r["kept_true"])
        out.append(dict(source="planted_true_C_universe", set=setname, universe="cut with other_a/b present",
                        margin=m, kept_fraction=kt / tot_true_C, kept_unweighted_fraction="",
                        rho=r["accuracy"]))
        out.append(dict(source="planted_true_all_ed10_bound", set=setname, universe="own edits<=10, assumes unsearched true lost",
                        margin=m, kept_fraction=kt / tot_true_all, kept_unweighted_fraction="",
                        rho=r["accuracy"]))
with open(f"{OUT}/margin_transfer.tsv", "w") as o:
    H = list(out[0].keys()); o.write("\t".join(H) + "\n")
    for r in out:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
print(open(f"{OUT}/margin_transfer.tsv").read())
