#!/usr/bin/env python3
"""R1-M8: per chromosome end, Ambrosini et al. 2007 subtelomeric duplicons shared with another subtelomere (Additional Data File 3,
parsed by ambrosini_s3_parse.py; query coordinates from the telomeric end of the Riethman 500 kb subtelomere assembly) against our
PHRs on the same end. Ambrosini side, at %IDeach >= 90 (their threshold) and >= 95 (our PHR identity): bp of query sequence with
at least one duplicon on another subtelomere, and the telomere-anchored extent, i.e. the end of the run of such intervals that
starts within 15 kb of the assembly end, joining gaps of up to 15 kb (as our caller bridges up to three failed 5 kb windows).
PHR side (final call): flanks, flanks with a PHR, median PHR length, CHM13 PHR length.
usage: ambrosini_vs_phr.py AMBROSINI_TSV CALLS_TSV OUT_TSV"""
import csv, collections, statistics as st, sys
amb, calls, out = sys.argv[1:4]
def merge(iv, gap=0):
    o = []
    for s, e in sorted(iv):
        if o and s <= o[-1][1] + gap: o[-1][1] = max(o[-1][1], e)
        else: o.append([s, e])
    return o
sh = {90: collections.defaultdict(list), 95: collections.defaultdict(list)}; ends = set()
for r in csv.DictReader(open(amb), delimiter="\t"):
    q, t = r["query_end"], r["aligned_target"]; ends.add(q)
    if t.startswith("chr") or t == q: continue
    for th in sh:
        if float(r["id_each"]) >= th: sh[th][q].append((int(r["query_start"]) - 1, int(r["query_stop"])))
ph = collections.defaultdict(list); chm = {}
for r in csv.DictReader(open(calls), delimiter="\t"):
    e = r["self_chr"].replace("chr", "") + r["arm"][0]; L = 0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])
    ph[e].append(L)
    if r["seq"].startswith("CHM13#"): chm[e] = L
key = lambda s: (s.replace("Xp_Yp", "Xp").rstrip("pq").replace("X", "23").replace("Y", "24").zfill(2), s[-1])
cols = ["end", "amb_shared_bp_id90", "amb_extent_id90", "amb_shared_bp_id95", "amb_extent_id95", "flanks", "flanks_with_phr", "phr_median_bp", "chm13_phr_bp"]
rows = []
for e in sorted(set(ph) | ends, key=key):
    a = "Xp_Yp" if e in ("Xp", "Yp") else e; row = [e]
    for th in (90, 95):
        iv = merge(sh[th].get(a, [])) if a in ends else None
        if iv is None: row += ["NA", "NA"]; continue
        run = merge(iv, 15000); ext = run[0][1] if run and run[0][0] <= 15000 else 0
        row += [sum(y - x for x, y in iv), ext]
    v = ph.get(e, []); w = [x for x in v if x > 0]
    row += [len(v), len(w), st.median(w) if w else 0, chm.get(e, "NA")]
    rows.append(row)
with open(out, "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")
for r in rows: print("\t".join(map(str, r)))
