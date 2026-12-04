#!/usr/bin/env python3
"""Keep only the arms (haplotype labels, e.g. chr8_MATERNAL_p) whose arm has unique bp in REGIONS_TSV (unique_bins_contacts.py
OUT.NAME.regions.tsv), so that the all-bins matrix can be compared with the unique-bins matrix on the same arms.
usage: subset_arm_matrix.py MATRIX_TSV REGIONS_TSV OUT_TSV"""
import sys, re
m, r, o = sys.argv[1:4]
keep = set()
for l in list(open(r))[1:]:
    c = l.rstrip("\n").split("\t")
    if int(c[4]) > 0: keep.add(re.sub(r"_(MATERNAL|PATERNAL)", "", c[0]))
rows = [l.rstrip("\n").split("\t") for l in open(m)]
labs = rows[0][1:]; idx = [i for i, l in enumerate(labs) if re.sub(r"_(MATERNAL|PATERNAL)", "", l) in keep]
with open(o, "w") as f:
    f.write("\t" + "\t".join(labs[i] for i in idx) + "\n")
    for i in idx: f.write(rows[i + 1][0] + "\t" + "\t".join(rows[i + 1][j + 1] for j in idx) + "\n")
print(f"{m}: kept {len(idx)} of {len(labs)} labels ({len(keep)} arms with unique bp)", file=sys.stderr)
