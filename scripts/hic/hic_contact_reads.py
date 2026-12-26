#!/usr/bin/env python3
"""Read pairs of Hi-C with the two mates in PHRs of different chromosomes, in the table of contact_reads.py (one line per mate, sequence = the aligned part of the mate, for contact_read_check.py). Input: SAM of mate 1 and of mate 2 in
the same order (bowtie2 --reorder). With ALL_VALID_PAIRS it also prints how many mates have the place that HiC-Pro gave. usage: hic_contact_reads.py SAM1 SAM2 DOMAINS_TSV OUT_TSV_GZ [ALL_VALID_PAIRS_OF_THE_READS]"""
import collections, csv, gzip, sys, pysam
D = collections.defaultdict(list); n = collections.Counter(); hp = {}
for d in csv.DictReader(open(sys.argv[3]), delimiter="\t"): D[d["chrom"]].append((d["end"], int(d["phr_start"]), int(d["phr_end"])))
for l in open(sys.argv[5]) if len(sys.argv) > 5 else (): v = l.split("\t"); hp[v[0]] = {(v[1], int(v[2])), (v[4], int(v[5]))}
place = lambda a: next((e for e, p, q in D.get(a.reference_name, ()) if p <= (a.reference_start + a.reference_end) // 2 < q), None)
with pysam.AlignmentFile(sys.argv[1]) as f, pysam.AlignmentFile(sys.argv[2]) as g, gzip.open(sys.argv[4], "wt") as o:
    print("read", "monomer", "end", "region", "chrom", "start", "stop", "strand", "mapq", "edits", "aligned", "length", "sequence", sep="\t", file=o)
    for a, b in zip(f, g, strict=True):
        assert a.query_name == b.query_name; n["pairs"] += 1
        if a.is_unmapped or b.is_unmapped: n["unmapped"] += 1; continue
        if hp: five = {(x.reference_name, x.reference_end if x.is_reverse else x.reference_start + 1) for x in (a, b)}; n["both mates at the place of HiC-Pro"] += all(any(c == u and abs(p - q) <= 1 for u, q in hp[a.query_name]) for c, p in five)
        e = [place(x) for x in (a, b)]
        if None in e or a.reference_name == b.reference_name: continue
        n["mates in PHRs of two chromosomes"] += 1
        for i, (x, y) in enumerate(zip((a, b), e), 1): print(a.query_name, f"{a.query_name}/{i}", y, "PHR", x.reference_name, x.reference_start, x.reference_end, "-" if x.is_reverse else "+", x.mapping_quality, x.get_tag("NM"), x.query_alignment_length, x.query_length, x.query_alignment_sequence, sep="\t", file=o)
print(dict(n), file=sys.stderr); assert n["mates in PHRs of two chromosomes"]
