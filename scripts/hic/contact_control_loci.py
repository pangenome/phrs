#!/usr/bin/env python3
"""Tables for the certain contacts of the matched duplications (Referee 1, major point 5): the PHR loci of the PHR pairs that found a control and the control loci, both of 5 kb or more, as in sd_contact_correlation.py --phr-matched-only.
Writes OUT.reads.domains.tsv (all loci, a monomer belongs to a locus when its middle is inside it), OUT.{phr,control,both}_null.domains.tsv (the same loci with 20 kb on each side, for the searches and the simulations), the .regions.txt for
samtools faidx, and OUT.pairs.tsv: every locus with two loci of the same set on other chromosomes, so all loci give as many simulated monomers. usage: contact_control_loci.py PAIRS_TSV FAI OUT"""
import collections, csv, sys
pairs, fai, out = sys.argv[1:]; size = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}; R = list(csv.DictReader(open(pairs), delimiter="\t")); used = {r["phr_pair"] for r in R if r["set"] == "control"}; L = collections.defaultdict(set)
for r in R:
    if r["set"] == "PHR" and r["phr_pair"] not in used: continue
    for s in "AB": L["phr" if r["set"] == "PHR" else "control"].add((r["chr" + s], int(r["start" + s]), int(r["end" + s])))
base = lambda c: c.removesuffix("_MATERNAL").removesuffix("_PATERNAL"); K = {s: sorted(x for x in v if x[2] - x[1] >= 5000) for s, v in L.items()}; print({s: (len(L[s]), len(K[s]), sum(e - b for _, b, e in K[s])) for s in L}, "loci, of 5 kb or more, bp", file=sys.stderr)
a = sorted(K["phr"] + K["control"]); assert all(x[0] != y[0] or x[2] <= y[1] for x, y in zip(a, a[1:])), "loci overlap"
def dom(p, v, m):
    with open(p, "w") as o:
        print("end", "chrom", "arm", "phr_start", "phr_end", "flank_start", "flank_end", "ext_start", "ext_end", sep="\t", file=o)
        for c, b, e in v: print(f"{c}:{b + 1}-{e}", c, "q", b, e, b, b, max(b - m, 0), min(e + m, size[c]), sep="\t", file=o)
dom(out + ".reads.domains.tsv", a, 0)
for s, v in (*K.items(), ("both", a)):
    dom(f"{out}.{s}_null.domains.tsv", v, 20000); open(f"{out}.{s}_null.regions.txt", "w").writelines(f"{c}:{max(b - 20000, 0) + 1}-{min(e + 20000, size[c])}\n" for c, b, e in v)
with open(out + ".pairs.tsv", "w") as o:
    for v in K.values():
        w = sorted(v, key=lambda x: (base(x[0]), x)); h = len(w) // 2
        for i, x in enumerate(w): y = w[(i + h) % len(w)]; assert base(x[0]) != base(y[0]); print(f"{x[0]}:{x[1] + 1}-{x[2]}", f"{y[0]}:{y[1] + 1}-{y[2]}", 1, sep="\t", file=o)
