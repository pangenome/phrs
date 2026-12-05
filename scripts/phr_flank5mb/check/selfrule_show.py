#!/usr/bin/env python3
"""Print, for the given flanks, each 5 kb window up to MAXKB: distance, chromosomes with >= 5 alignments, own chromosome among them.
usage: selfrule_show.py PER_WINDOW.tsv MAXKB FLANK..."""
import sys, csv
pw, maxkb, fl = sys.argv[1], int(sys.argv[2]), set(sys.argv[3:])
rows = [r for r in csv.DictReader(open(pw), delimiter="\t") if r["seq"] in fl]
for r in sorted(rows, key=lambda r: (r["seq"], int(r["dist_from_telomere"]))):
    d = int(r["dist_from_telomere"])
    if d < maxkb * 1000: print(r["seq"].split("_")[-2], r["seq"].split("#")[0], d // 1000, r["n_chrs"], "own" if r["self_chr"] in r["chrs_involved"].split(",") else "NO-own", r["chrs_involved"], sep="\t")
