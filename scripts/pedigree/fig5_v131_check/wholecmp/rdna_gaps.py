#!/usr/bin/env python3
"""Ns inside the rDNA arrays (cenSat annotation, first to last rDNA record of the short arm, 10 kb on each side) of every acrocentric copy that the three transmissions compare: both copies of PAN011, PAN010 and PAN027, and the scanned copy of PAN028."""
import collections, importlib.util as u, re
V = "/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/"
g = u.spec_from_file_location("x", V + "v132/wholecmp/scripts/runs_exact_match.py"); m = u.module_from_spec(g); g.loader.exec_module(m)
AC = ("chr13", "chr14", "chr15", "chr21", "chr22"); PAD = 10000; print("sample", "chrom", "copy", "rdna_start", "rdna_end", "N_bp", "gaps", sep="\t"); K = collections.Counter()
def rd(s):
    d = {}
    for l in open(f"{V}annot_v132/{s}.polished.diploid.cenSat.bed"):
        x = l.split("\t"); p = x[0].split(".")
        if len(p) == 3 and p[1] in AC and x[3].startswith("rDNA"): a, b = d.get((p[1], p[2]), (1 << 60, 0)); d[p[1], p[2]] = min(a, int(x[1])), max(b, int(x[2]))
    return d
def seqs():
    for t, s in (("pat", "PAN011"), ("mat", "PAN010"), ("kid", "PAN027")):
        for h in m.T[t][1]:
            c = m.ch(h); k = re.search(r"h(\d)_", h)
            if c in AC: yield s, c, {"1": ("haplotype1", "maternal"), "2": ("haplotype2", "paternal")}[k[1]], m.T[t], h
    for h in m.Q["kid"][1]:
        c = m.ch(h)
        if c in AC: yield "PAN028", c, None, m.Q["kid"], h
KID = {"chr14": "haplotype2", "chr15": "haplotype2", "chr21": "haplotype2", "chr22": "haplotype2", "chr13": "haplotype1"}  # maternal copy, margins.py KID_H2
for s, c, haps, (f, i), h in seqs():
    d = rd(s); k = next(x for x in (haps or (KID[c],)) if (c, x) in d); a, b = d[c, k]; z = m.seq(f, i, h, max(0, a - PAD), b + PAD); n = z.count(b"N"); K[s, n > 0] += 1; print(s, c, k, a, b, n, len(re.findall(b"N+", z)), sep="\t")
print("#", dict(K), "with N", sum(v for (s, x), v in K.items() if x), "of", sum(K.values()))
