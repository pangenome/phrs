#!/usr/bin/env python3
"""Per-superpopulation descriptives of a PHR call (R5 minor 11): individuals, haplotypes, flanks, PHRs, fraction of flanks with a PHR,
arms with PHRs, median PHR length and PHRs at the flank edge. Sample of a flank = text before the first '#'; superpopulation from
data/hprcv2.sample_superpopulation.tsv (columns sample, superpopulation; sources per sample). CHM13 is reported apart; any other
sample without a label is fatal.
usage: phr_superpop_descriptives.py CALLS_TSV LABELS_TSV FLANK_LEN OUT_TSV"""
import csv, collections, statistics as st, sys
calls, meta, flen, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
sp = {r["sample"]: r["superpopulation"] for r in csv.DictReader(open(meta), delimiter="\t")}
g = collections.defaultdict(lambda: {"ind": set(), "hap": set(), "fl": 0, "L": [], "arms": set()})
for r in csv.DictReader(open(calls), delimiter="\t"):
    s, h = r["seq"].split("#")[:2]
    if s not in sp and s != "CHM13": sys.exit(f"FATAL no superpopulation for {s}")
    k = sp.get(s, "CHM13")
    d = g[k]; d["ind"].add(s); d["hap"].add(s + "#" + h); d["fl"] += 1
    if r["region_start"] != ".":
        d["L"].append(int(r["region_end"]) - int(r["region_start"])); d["arms"].add(r["self_chr"] + "_" + r["arm"][0])
cols = ["superpopulation", "individuals", "haplotypes", "flanks", "phrs", "phr_fraction", "arms_with_phrs", "median_phr_kb", "phrs_at_flank_edge"]
with open(out, "w") as o:
    o.write("\t".join(cols) + "\n")
    for k in sorted(g):
        d = g[k]; row = [k, len(d["ind"]), len(d["hap"]), d["fl"], len(d["L"]), f"{len(d['L']) / d['fl']:.3f}", len(d["arms"]),
                         f"{st.median(d['L']) / 1e3:.1f}", sum(x >= flen for x in d["L"])]
        o.write("\t".join(map(str, row)) + "\n"); print("\t".join(map(str, row)))
