#!/usr/bin/env python3
"""Merqury QV per short-read source for v1.3.1, v1.3.1-patch1 and v1.3.2 (user 2026-12-11: main QV stays Illumina cell, the others as extra columns).
usage (in washu_v131): qv_sources.py OUT_TSV
sources: illumina_cell (merqury/v131, p1/merqury/p1, merqury/v132r4), element_cell (*el), illumina_blood (*bl), all_short (*all), from all_meryl.sh and source_qv.sh.
out: sample, haplotype (1, 2, both), version, then error_kmers and QV per source. Exits with an error when a .qv file is missing.
"""
import sys
V = {"v1.3.1": ("merqury/v131", "merqury/v131"), "v1.3.1-patch1": ("p1/merqury/p1", "merqury/p1"), "v1.3.2": ("merqury/v132r4", "merqury/v132")}
S = [("illumina_cell", ""), ("element_cell", "el"), ("illumina_blood", "bl"), ("all_short", "all")]
rows = {}
for sm in ("PAN010", "PAN011", "PAN027", "PAN028"):
    for v, (cell, base) in V.items():
        for src, suf in S:
            p = f"{cell if not suf else base + suf}/{sm}/{sm}.qv"
            for l in open(p):
                x = l.rstrip("\n").split("\t"); h = "both" if x[0] == "Both" else x[0].split("_hap")[1]
                rows.setdefault((sm, h, v), {})[src] = (x[1], x[3])
            print(f"read {p}", file=sys.stderr)
with open(sys.argv[1], "w") as f:
    f.write("sample\thaplotype\tversion\t" + "\t".join(f"error_kmers_{s}\tQV_{s}" for s, _ in S) + "\n")
    for (sm, h, v), d in rows.items(): f.write(f"{sm}\t{h}\t{v}\t" + "\t".join(f"{d[s][0]}\t{d[s][1]}" for s, _ in S) + "\n")
print(f"wrote {sys.argv[1]}: {len(rows)} rows", file=sys.stderr)
