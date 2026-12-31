#!/usr/bin/env python3
"""Parse the bowtie2 re-mapping of the deterministically regenerated step2b simulated reads into a
read table (one row per monomer), analogous to the real neighbours/G.reads.tsv.gz table.

Run with the porec python (pysam):
  /moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 scripts/r2_03_sim_read_table.py
"""
import collections, csv, os
import pysam

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
L = f"{REPO}/reconciliation/lanes/C"
OUT = f"{L}/r2_tables"
TMP = f"{L}/tmp"

sel = list(csv.DictReader(open(f"{OUT}/sim_selected_contacts.tsv"), delimiter="\t"))
by = collections.defaultdict(list)
for r in sel:
    by[r["genome"]].append(r)

rows = []
summary = []
for G in ("CHM13", "HG002"):
    W = list(csv.DictReader(open(f"{SIM}/flank_bridge/data_fb/{G}.windows.tsv"), delimiter="\t"))
    fl = collections.defaultdict(list)
    for w in W:
        e = int(w["edge"]); q = w["arm"] == "q"
        lo, hi = (max(e - 100000, 0), e) if q else (e, e + 100000)
        fl[w["chrom"]].append((lo, hi, w["end"]))
    def where(chrom, pos):
        for lo, hi, end in fl.get(chrom, []):
            if lo <= pos < hi: return end
        return None
    sam = {}
    for SD in sorted({x["seed"] for x in by[G]}):
        for r in (1, 2):
            p = f"{TMP}/sam/{G}_{SD}_{r}.sam"
            with pysam.AlignmentFile(p) as f:
                for a in f.fetch(until_eof=True):
                    if a.is_unmapped or a.is_secondary or a.is_supplementary:
                        continue
                    sam[(SD, r, a.query_name)] = a
    n_ok = n_same = n_miss = 0
    for x in by[G]:
        key = x["read"]
        a1, a2 = sam.get((x["seed"], 1, key)), sam.get((x["seed"], 2, key))
        if a1 is None or a2 is None:
            n_miss += 1
            summary.append(dict(genome=G, seed=x["seed"], read=x["read"], status="missing",
                                same_pair="", arm_a_remap="", arm_b_remap="", mapq_a="", mapq_b=""))
            continue
        got = []
        for r, a in ((1, a1), (2, a2)):
            mid = (a.reference_start + a.reference_end) // 2
            end = where(a.reference_name, mid)
            got.append((r, a, mid, end))
        if any(g[3] is None for g in got):
            n_miss += 1
            summary.append(dict(genome=G, seed=x["seed"], read=x["read"], status="outside_exact",
                                same_pair="", arm_a_remap=got[0][3] or "", arm_b_remap=got[1][3] or "",
                                mapq_a=got[0][1].mapping_quality, mapq_b=got[1][1].mapping_quality))
            continue
        arms = [g[3].replace("_MATERNAL", "").replace("_PATERNAL", "") for g in got]
        same = sorted(arms) == sorted([x["arm_a"], x["arm_b"]]) and arms[0] != arms[1]
        n_ok += 1; n_same += same
        summary.append(dict(genome=G, seed=x["seed"], read=x["read"], status="ok",
                            same_pair=int(same), arm_a_remap=got[0][3], arm_b_remap=got[1][3],
                            mapq_a=got[0][1].mapping_quality, mapq_b=got[1][1].mapping_quality))
        for r, a, mid, end in got:
            rows.append(dict(genome=G, seed=x["seed"], read=x["read"],
                             monomer=f"{key}/{r}", end=end,
                             arm=end.replace("_MATERNAL", "").replace("_PATERNAL", ""),
                             chrom=a.reference_name, start=a.reference_start, stop=a.reference_end,
                             strand="-" if a.is_reverse else "+",
                             mapq=a.mapping_quality,
                             edits=int(a.get_tag("NM")),
                             aligned=a.query_alignment_length, length=a.query_length,
                             sequence=a.query_alignment_sequence))
    print(G, "selected", len(by[G]), "both placed in exact flank", n_ok, "same arm pair", n_same,
          "missing/outside", n_miss, flush=True)

with open(f"{OUT}/sim_read_table.tsv", "w") as o:
    H = ["genome", "seed", "read", "monomer", "end", "arm", "chrom", "start", "stop", "strand",
         "mapq", "edits", "aligned", "length", "sequence"]
    o.write("\t".join(H) + "\n")
    for r in rows:
        o.write("\t".join(str(r[h]) for h in H) + "\n")
with open(f"{OUT}/sim_remap_summary.tsv", "w") as o:
    H = list(summary[0].keys()); o.write("\t".join(H) + "\n")
    for r in summary:
        o.write("\t".join(str(r[h]) for h in H) + "\n")
print("wrote", len(rows), "monomer rows")
