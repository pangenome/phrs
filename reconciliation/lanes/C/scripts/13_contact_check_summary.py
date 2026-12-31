#!/usr/bin/env python3
"""Contact-level calibration summary from the check tables used by flank_bridge step 7 (extra_edits, one_end,
aligned length, edits, zero-edit share). Output: tables/contact_check_summary.tsv"""
import collections, csv, os
import numpy as np

SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
OUT = "/home/erikg/phrs/reconciliation/lanes/C/tables"
sets = [
    ("Hi-C HG002", "real", f"{SIM}/certain/review/inter/wgh/hg002hic.wgh.tsv"),
    ("Hi-C HG002", "sim", f"{SIM}/realdist/contact_reads/hg002hicsim31.check.tsv"),
    ("Hi-C CHM13", "real", f"{SIM}/certain/review/inter/wgh/chm13.wgh.tsv"),
    ("Hi-C CHM13", "sim", f"{SIM}/realdist/contact_reads/chm13sim31.check.tsv"),
    ("Pore-C HG002", "real", f"{SIM}/realdist/contact_reads/porec.wgh.tsv"),
    ("Pore-C HG002", "sim", f"{SIM}/realdist/contact_reads/psim.check.tsv"),
    ("CiFi HG002", "real", f"{SIM}/realdist/contact_reads/cifi.wgh.tsv"),
    ("CiFi HG002", "sim", f"{SIM}/realdist/contact_reads/simfix.check.tsv"),
]
rows = []
for tech, ds, path in sets:
    if not os.path.exists(path):
        print("MISSING", path); continue
    n = collections.Counter(); las = []; eds = []
    with open(path) as f:
        rd = csv.DictReader(f, delimiter="\t")
        for x in rd:
            n["contacts"] += 1
            ea = int(x["edits_a"]); eb = int(x["edits_b"]); la = int(x["length_a"]); lb = int(x["length_b"])
            edmax = max(ea, eb)
            ex = x["extra_edits"]; ex = int(ex) if ex not in ("NA", "") else -1
            if edmax <= 10: n["ed10"] += 1
            if ex >= 3: n["ex3"] += 1
            if edmax <= 10 and ex >= 3: n["ed10_ex3"] += 1
            oe = x.get("one_end", "NA")
            if oe not in ("NA", ""):
                oearm = oe.replace("_MATERNAL", "").replace("_PATERNAL", "")
                if not (oearm.endswith("_p") or oearm.endswith("_q")): n["one_end_whole_chrom"] += 1
            # sample aligned lengths/edits (collect all up to 2M values)
            las.extend((la, lb)); eds.extend((ea, eb))
    las = np.array(las); eds = np.array(eds)
    rows.append(dict(tech=tech, dataset=ds, contacts=n["contacts"], ed10=n["ed10"], ed10_share=100 * n["ed10"] / n["contacts"],
                     ex3=n["ex3"], ex3_share=100 * n["ex3"] / n["contacts"], ed10_ex3=n["ed10_ex3"],
                     one_end_whole_chrom=n["one_end_whole_chrom"],
                     one_end_whole_chrom_share=100 * n["one_end_whole_chrom"] / n["contacts"],
                     median_aligned_length=float(np.median(las)), median_edits=float(np.median(eds)),
                     mean_edits=float(eds.mean()), zero_edit_share=100 * float((eds == 0).mean())))
with open(f"{OUT}/contact_check_summary.tsv", "w") as o:
    H = list(rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in rows: o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
print(open(f"{OUT}/contact_check_summary.tsv").read())
