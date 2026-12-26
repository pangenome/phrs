#!/usr/bin/env python3
"""Primary monomer alignments in the extended domains of the chromosome ends: end, region (PHR, flank, other), length, aligned bases, MAPQ, and the number of the other monomers of the same read that map in a PHR
or in the unique sequence next to one (= the contacts that the monomer makes there), the read, and the middle position of the alignment. usage: monomer_table.py BAM DOMAINS_TSV OUT_TSV_GZ"""
import collections, csv, gzip, sys, pysam
D = collections.defaultdict(list); n = collections.Counter(); T = []; K = collections.Counter()
for d in csv.DictReader(open(sys.argv[2]), delimiter="\t"): D[d["chrom"]].append((d["end"], *(int(d[k]) for k in ("ext_start", "ext_end", "phr_start", "phr_end", "flank_start", "flank_end"))))
with pysam.AlignmentFile(sys.argv[1], check_sq=False) as b:
    for a in b.fetch(until_eof=True):
        if a.is_unmapped or a.is_secondary or a.is_supplementary: n["unmapped, secondary or supplementary"] += 1; continue
        m = (a.reference_start + a.reference_end) // 2; k = [x for x in D.get(a.reference_name, ()) if x[1] <= m < x[2]]; n["in a domain" if k else "outside the domains"] += 1; r = a.query_name.split(":")[0]
        g = [(e, "PHR" if p <= m < q else "flank" if f <= m < h else "other") for e, _, _, p, q, f, h in k]; K[r] += any(w != "other" for _, w in g); T += [(r, e, w, m, a.query_length, a.query_alignment_length, a.mapping_quality) for e, w in g]
with gzip.open(sys.argv[3], "wt") as o:
    print("end", "region", "length", "aligned", "mapq", "others", "read", "position", sep="\t", file=o)
    for r, e, w, m, *v in T: print(e, w, *v, max(K[r] - (w != "other"), 0), r, m, sep="\t", file=o)
print("monomers", dict(n), "reads in the domains", len(K), file=sys.stderr)
