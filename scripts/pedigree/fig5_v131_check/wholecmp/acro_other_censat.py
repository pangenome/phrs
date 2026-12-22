#!/usr/bin/env python3
"""Centromere and satellite annotation (cenSat, lifted to v1.3.2) under the runs between an acrocentric short arm and another chromosome, on both sides.
usage (octopus01): python3 acro_other_censat.py Fig5_pedigree_runs.tsv ANNOT_DIR > acro_other_censat.tsv   (log on stderr)"""
import csv, sys
HAP = {"PAN027#1": "maternal", "PAN027#2": "paternal"}
runs = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["category"] == "acro_other"]; print(len(runs), "runs from", sys.argv[1], file=sys.stderr)
print("transmission", "run_id", "side", "interval", "annotation", "start", "end", "overlap_bp", sep="\t")
for r in runs:
    for side in ("query", "donor"):
        n, ab = r[side].rsplit(":", 1); a, b = map(int, ab.split("-")); p, h, c = n.split("#"); name = f"{p}.{c}.{HAP.get(p + '#' + h, 'haplotype' + h)}"; k = 0
        for l in open(f"{sys.argv[2]}/{p}.polished.diploid.cenSat.bed"):
            f = l.rstrip("\n").split("\t")
            if f[0] == name and int(f[1]) < b and int(f[2]) > a: k += 1; print(r["transmission"], r["run_id"], side, r[side], f[3].split("(")[0], f[1], f[2], min(int(f[2]), b) - max(int(f[1]), a), sep="\t")
        print(side, r[side], name, k, "annotation records", file=sys.stderr)
