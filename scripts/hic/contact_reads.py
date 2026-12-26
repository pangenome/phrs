#!/usr/bin/env python3
"""Reads that give contacts between PHRs of different chromosomes, with all their mapped monomers: one line per primary monomer alignment with the end and the region (PHR, flank, other, . outside the extended domains),
the place, MAPQ, edit distance, and the sequence as read. Input: BAM grouped by read (output order of minimap2). usage: samtools view -u ... | contact_reads.py - DOMAINS_TSV OUT_TSV_GZ"""
import collections, csv, gzip, itertools, sys, pysam
D = collections.defaultdict(list); n = collections.Counter()
for d in csv.DictReader(open(sys.argv[2]), delimiter="\t"): D[d["chrom"]].append((d["end"], *(int(d[k]) for k in ("ext_start", "ext_end", "phr_start", "phr_end", "flank_start", "flank_end"))))
def place(a):
    m = (a.reference_start + a.reference_end) // 2
    return next(((e, "PHR" if p <= m < q else "flank" if f <= m < h else "other") for e, s, t, p, q, f, h in D.get(a.reference_name, ()) if s <= m < t), (".", "."))
with pysam.AlignmentFile(sys.argv[1], check_sq=False) as b, gzip.open(sys.argv[3], "wt") as o:
    print("read", "monomer", "end", "region", "chrom", "start", "stop", "strand", "mapq", "edits", "aligned", "length", "sequence", sep="\t", file=o)
    for r, g in itertools.groupby(b.fetch(until_eof=True), key=lambda a: a.query_name.split(":")[0]):
        g = [a for a in g if not (a.is_unmapped or a.is_secondary or a.is_supplementary)]; n["reads"] += 1; n["mapped monomers"] += len(g); v = [(a, *place(a)) for a in g]
        if len({a.reference_name for a, _, w in v if w == "PHR"}) < 2: continue
        n["reads with PHRs of two or more chromosomes"] += 1
        for a, e, w in v: print(r, a.query_name, e, w, a.reference_name, a.reference_start, a.reference_end, "-" if a.is_reverse else "+", a.mapping_quality, a.get_tag("NM"), a.query_alignment_length, a.query_length, a.get_forward_sequence(), sep="\t", file=o)
print(dict(n), file=sys.stderr); assert n["mapped monomers"]
