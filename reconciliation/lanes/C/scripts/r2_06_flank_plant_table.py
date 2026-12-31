#!/usr/bin/env python3
"""Parse the bowtie2 re-mapping of the flank-planted true-contact reads (scripts/r2_flank_plant.py),
build the read table and prepare whole-genome edit queries (run with the porec python for pysam)."""
import collections, csv, os
import pysam

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
L = f"{REPO}/reconciliation/lanes/C"
OUT = f"{L}/r2_tables"; TMP = f"{L}/tmp"

rows = []
mid = collections.defaultdict(list)
queries = collections.defaultdict(dict)
for G in ("CHM13", "HG002"):
    W = list(csv.DictReader(open(f"{SIM}/flank_bridge/data_fb/{G}.windows.tsv"), delimiter="\t"))
    fl = collections.defaultdict(list)
    for w in W:
        e = int(w["edge"]); q = w["arm"] == "q"
        lo, hi = (max(e - 100000, 0), e) if q else (e, e + 100000)
        fl[w["chrom"]].append((lo, hi, w["end"]))
    def where(c, p):
        for lo, hi, end in fl.get(c, []):
            if lo <= p < hi: return end
        return None
    sam = {}
    for r in (1, 2):
        with pysam.AlignmentFile(f"{TMP}/flankplant_sam/{G}_{r}.sam") as f:
            for a in f.fetch(until_eof=True):
                if a.is_unmapped or a.is_secondary or a.is_supplementary: continue
                sam[(r, a.query_name)] = a
    names = sorted({k[1] for k in sam})
    for name in names:
        a1, a2 = sam.get((1, name)), sam.get((2, name))
        if a1 is None or a2 is None:
            rows.append(dict(genome=G, read=name, status="missing", correct="", end_a="", end_b="",
                             true_a="", true_b="", edits_a="", edits_b="", mapq_a="", mapq_b=""))
            continue
        t = name.split(":")
        if len(t) < 7:
            continue
        te1 = where(t[1], int(t[2]) - 1); te2 = where(t[4], int(t[5]) - 1)
        e1 = where(a1.reference_name, (a1.reference_start + a1.reference_end) // 2)
        e2 = where(a2.reference_name, (a2.reference_start + a2.reference_end) // 2)
        if e1 is None or e2 is None:
            rows.append(dict(genome=G, read=name, status="outside_exact", correct="",
                             end_a=e1 or "", end_b=e2 or "", true_a=te1 or "", true_b=te2 or "",
                             edits_a=int(a1.get_tag("NM")) if a1.has_tag("NM") else "",
                             edits_b=int(a2.get_tag("NM")) if a2.has_tag("NM") else "",
                             mapq_a=a1.mapping_quality, mapq_b=a2.mapping_quality))
            continue
        norm = lambda z: z.replace("_MATERNAL", "").replace("_PATERNAL", "")
        correct = (te1 is not None and te2 is not None and
                   sorted([norm(e1), norm(e2)]) == sorted([norm(te1), norm(te2)]) and
                   norm(e1) != norm(e2))
        rows.append(dict(genome=G, read=name, status="ok", correct=int(correct),
                         end_a=e1, end_b=e2, true_a=te1 or "", true_b=te2 or "",
                         edits_a=int(a1.get_tag("NM")), edits_b=int(a2.get_tag("NM")),
                         mapq_a=a1.mapping_quality, mapq_b=a2.mapping_quality))
        if e1 != e2:
            for tag, a, e in (("a", a1, e1), ("b", a2, e2)):
                mon = f"{G}|{name}|{tag}"
                own = int(a.get_tag("NM"))
                seq = a.query_alignment_sequence
                key = (seq, own + 8)
                d = queries[G]
                if key not in d: d[key] = len(d)
                base = a.reference_name
                for suf in ("_MATERNAL", "_PATERNAL"): base = base.replace(suf, "")
                mid[G].append((mon, d[key], own, base, a.reference_name, e, seq))
    print(G, "reads", len(names), "ok rows", sum(1 for r in rows if r["genome"] == G and r["status"] == "ok"),
          "correct", sum(1 for r in rows if r["genome"] == G and str(r["correct"]) == "1"),
          "unique seq queries", len(queries[G]), flush=True)

with open(f"{OUT}/flank_plant_contacts.tsv", "w") as o:
    H = ["genome", "read", "status", "correct", "end_a", "end_b", "true_a", "true_b",
         "edits_a", "edits_b", "mapq_a", "mapq_b"]
    o.write("\t".join(H) + "\n")
    for r in rows: o.write("\t".join(str(r.get(h, "")) for h in H) + "\n")
for G in ("CHM13", "HG002"):
    with open(f"{TMP}/flankplant_queries_{G}.tsv", "w") as o:
        for (seq, k), i in queries[G].items(): o.write(f"{i}\t{seq}\t{k}\n")
    with open(f"{TMP}/flankplant_mate_ids_{G}.tsv", "w") as o:
        o.write("monomer\tid\town\tbase_chrom\tchrom\tend\tsequence\n")
        for row in mid[G]: o.write("\t".join(map(str, row)) + "\n")
print("wrote", len(rows), "contact rows")
