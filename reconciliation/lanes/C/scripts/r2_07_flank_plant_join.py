#!/usr/bin/env python3
"""Compute whole-genome alternative margins for the flank-planted true contacts and compare the
margin-filter retention with (i) real clean-arm flank contacts (neighbours places tables) and (ii)
PHR-planted true contacts (tables/planted_recomputed.tsv).

Outputs:
  r2_tables/flank_plant_margins.tsv
  r2_tables/planting_calibration_transfer.tsv
"""
import collections, csv, re
import numpy as np

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
L = f"{REPO}/reconciliation/lanes/C"
OUT = f"{L}/r2_tables"; TMP = f"{L}/tmp"
base_of = lambda c: re.match(r"^(chr[0-9XYM]+)", c).group(1)

def load_edits(path):
    D = collections.defaultdict(dict)
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if len(f) < 4: continue
        i, c, d = int(f[0]), base_of(f[1]), int(f[2])
        old = D[i].get(c)
        if old is None or d < old: D[i][c] = d
    return D

# similarity lookup: all clean-arm 0-100 kb pairs, same rounded similarity as the counts table
SIMV = {}
for r in csv.DictReader(open(f"{OUT}/armpair_counts_six.tsv"), delimiter="	"):
    if r["armset"] == "3" and r["band"] == "0-100":
        SIMV[(r["arm_a"], r["arm_b"])] = float(r["similarity"])
def sim_of(a, b):
    return SIMV.get((a, b), SIMV.get((b, a), np.nan))

contacts = list(csv.DictReader(open(f"{OUT}/flank_plant_contacts.tsv"), delimiter="\t"))
# mate ids / edits per genome (HG002 restricted to own<=10 queries)
MATE = {}
ED = {}
for G, mf, ef in (("CHM13", f"{TMP}/flankplant_mate_ids_CHM13.tsv", f"{TMP}/flankplant_edits_CHM13.tsv"),
                  ("HG002", f"{TMP}/flankplant_mate_ids_HG002_ed10.tsv", f"{TMP}/flankplant_edits_HG002_ed10.tsv")):
    MID = {}
    for r in csv.DictReader(open(mf), delimiter="\t"):
        MID[r["monomer"]] = (int(r["id"]), int(r["own"]), r["base_chrom"])
    MATE[G] = MID; ED[G] = load_edits(ef)

out = []
for x in contacts:
    G = x["genome"]
    if x["status"] != "ok" or x["correct"] not in ("0", "1"):
        continue
    e_a, e_b = int(x["edits_a"]), int(x["edits_b"])
    if e_a > 10 or e_b > 10:
        continue
    if x["end_a"] == x["end_b"]:
        continue
    outs = []
    okq = True
    for tag, ed in (("a", e_a), ("b", e_b)):
        key = f"{G}|{x['read']}|{tag}"
        if key not in MATE[G]:
            okq = False; break
        i, own, ownb = MATE[G][key]
        D = ED[G].get(i, {})
        cand = [max(d - own, 0) for c, d in D.items() if c != ownb]
        outs.append(min(cand) if cand else 9)
    if not okq: continue
    mg = min(outs)
    a_n = x["end_a"].replace("_MATERNAL", "").replace("_PATERNAL", "")
    b_n = x["end_b"].replace("_MATERNAL", "").replace("_PATERNAL", "")
    s = sim_of(a_n, b_n)
    out.append(dict(genome=G, read=x["read"], correct=int(x["correct"]), arm_a=a_n, arm_b=b_n,
                    similarity=s, edits_a=e_a, edits_b=e_b, other_a=outs[0], other_b=outs[1], margin=mg))

with open(f"{OUT}/flank_plant_margins.tsv", "w") as o:
    H = list(out[0].keys()); o.write("\t".join(H) + "\n")
    for r in out:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# class cuts per genome
cuts = {}
for G in ("CHM13", "HG002"):
    sims = [float(r["similarity"]) for r in csv.DictReader(open(f"{OUT}/armpair_counts_six.tsv"), delimiter="\t")
            if r["genome"] == G and r["armset"] == "3" and r["band"] == "0-100"]
    pos = np.array([s for s in sims if s > 0]); cuts[G] = tuple(np.quantile(pos, [.5, .75]))
def cls(G, s):
    if np.isnan(s): return "na"
    q2, q3 = cuts[G]
    return "top" if s > q3 else "third" if s > q2 else "low"

rows = []
for G in ("CHM13", "HG002"):
    for subset, nm in ((out, "flank_plant_margins"),):
        S = [r for r in out if r["genome"] == G and r["correct"] == 1]
        for stratum, sel in [("ALL_correct", S), ("low", [r for r in S if cls(G, r["similarity"]) == "low"]),
                             ("third", [r for r in S if cls(G, r["similarity"]) == "third"]),
                             ("top", [r for r in S if cls(G, r["similarity"]) == "top"])]:
            n = len(sel); mg = [r["margin"] for r in sel]
            rows.append(dict(genome=G, source="flank_planted_correct", stratum=stratum, n=n,
                             m0=int(sum(1 for m in mg if m >= 0)), m1=int(sum(1 for m in mg if m >= 1)),
                             m2=int(sum(1 for m in mg if m >= 2)), m3=int(sum(1 for m in mg if m >= 3)),
                             m9=int(sum(1 for m in mg if m >= 9)),
                             share_m3=f"{sum(1 for m in mg if m >= 3) / n:.4g}" if n else "NA"))
        # all non-correct ok too
        S2 = [r for r in out if r["genome"] == G and r["correct"] == 0]
        n = len(S2); mg = [r["margin"] for r in S2]
        rows.append(dict(genome=G, source="flank_planted_incorrect", stratum="ALL", n=n,
                         m0=int(sum(1 for m in mg if m >= 0)), m1=int(sum(1 for m in mg if m >= 1)),
                         m2=int(sum(1 for m in mg if m >= 2)), m3=int(sum(1 for m in mg if m >= 3)),
                         m9=int(sum(1 for m in mg if m >= 9)),
                         share_m3=f"{sum(1 for m in mg if m >= 3) / n:.4g}" if n else "NA"))

# real clean-arm exact places rows (same definition as r2_05)
exm = collections.defaultdict(set)
for x in csv.DictReader(open("/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/flank_bridge/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1": exm[x["genome"]].add(x["arm"])
arm_of_end = lambda e: re.match(r"^(chr[0-9XYM]+)", e).group(1) + e[-2:]
for G in ("CHM13", "HG002"):
    R = []
    for x in csv.DictReader(__import__("gzip").open(f"/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/realdist/neighbours/{G}.places.tsv.gz", "rt"), delimiter="\t"):
        ea, eb = x["end_a"], x["end_b"]
        a, b = arm_of_end(ea), arm_of_end(eb)
        if a == b or base_of(a) == base_of(b) or a in exm[G] or b in exm[G]: continue
        if not (int(x["distance_a"]) < 100000 and int(x["distance_b"]) < 100000): continue
        R.append((a, b, min(int(x["other_a"]), int(x["other_b"]))))
    for stratum, sel in [("ALL", R), ("low", [r for r in R if cls(G, sim_of(r[0], r[1])) == "low"]),
                         ("third", [r for r in R if cls(G, sim_of(r[0], r[1])) == "third"]),
                         ("top", [r for r in R if cls(G, sim_of(r[0], r[1])) == "top"])]:
        n = len(sel); mg = [r[2] for r in sel]
        rows.append(dict(genome=G, source="real_clean_arm_places", stratum=stratum, n=n,
                         m0=int(sum(1 for m in mg if m >= 0)), m1=int(sum(1 for m in mg if m >= 1)),
                         m2=int(sum(1 for m in mg if m >= 2)), m3=int(sum(1 for m in mg if m >= 3)),
                         m9=int(sum(1 for m in mg if m >= 9)),
                         share_m3=f"{sum(1 for m in mg if m >= 3) / n:.4g}" if n else "NA"))

# PHR-planted true contacts from planted_recomputed.tsv (Hi-C only; margin = min other of searched C universe)
pr = list(csv.DictReader(open(f"{REPO}/reconciliation/lanes/C/tables/planted_recomputed.tsv"), delimiter="\t"))
den = {(r["set"], r["genome"]): r for r in csv.DictReader(open(f"{REPO}/reconciliation/lanes/C/tables/planted_denominators.tsv"), delimiter="\t")}
for G, setn in (("CHM13", "Hi-C CHM13"), ("HG002", "Hi-C HG002")):
    d = den[(setn, G)]
    ed10 = int(d["ed10_true"]); searched = int(d["other_present_true"])
    for m in (1, 2, 3, 9):
        r = [x for x in pr if x["set"] == setn and x["margin"] == str(m)][0]
        kt = int(r["kept_true"])
        rows.append(dict(genome=G, source="PHR_planted_searchedC", stratum=f"margin>={m}",
                         n=searched, m0=searched, m1=kt if m == 1 else "", m2=kt if m == 2 else "",
                         m3=kt if m == 3 else "", m9=kt if m == 9 else "",
                         share_m3=f"{kt / searched:.4g}" if m == 3 else ""))
        rows.append(dict(genome=G, source="PHR_planted_all_ed10_upperbound", stratum=f"margin>={m}",
                         n=ed10, m0=ed10, m1="", m2="", m3=kt if m == 3 else "", m9="",
                         share_m3=f"{kt / ed10:.4g}" if m == 3 else ""))

with open(f"{OUT}/planting_calibration_transfer.tsv", "w") as o:
    H = ["genome", "source", "stratum", "n", "m0", "m1", "m2", "m3", "m9", "share_m3"]
    o.write("\t".join(H) + "\n")
    for r in rows: o.write("\t".join(str(r.get(h, "")) for h in H) + "\n")

print(open(f"{OUT}/planting_calibration_transfer.tsv").read())
