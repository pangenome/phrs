#!/usr/bin/env python3
"""Extra edits of single simulated monomers on every sequence of the genome. A contact of monomers x and y is certain when no sequence of the genome holds both with fewer than 3 extra edits in all, so with these tables the share of
true contacts that the check recognizes follows for every pair of loci, from all pairs of their monomers (contact_certain_loci.py), without simulating every pair of loci. Monomers = lines of contact_reads.py or hic_contact_reads.py with region PHR.
usage: contact_monomers.py reads READS_TSV_GZ DOMAINS_TSV EXT_FASTA_GZ OUT_MONOMERS OUT_READS      own edits (to the locus with its margins, as in contact_read_check.py), and the input of genome_edits.cpp (own edits at most 10, search up to 8 more)
       contact_monomers.py join OUT_MONOMERS GENOME_EDITS OUT                                     adds the column extra: sequence:extra edits, comma separated, for all sequences with at most 8"""
import collections, csv, gzip, sys
if sys.argv[1] == "reads":
    import edlib
    rd, dom, fa, om, og = sys.argv[2:]; comp = str.maketrans("ACGTN", "TGCAN"); seq, k = collections.defaultdict(list), None
    for l in gzip.open(fa, "rt"):
        if l[0] == ">": k = l[1:].split()[0]
        else: seq[k].append(l.strip().upper())
    E = {d["end"]: "".join(seq[f"{d['chrom']}:{int(d['ext_start']) + 1}-{d['ext_end']}"]) for d in csv.DictReader(open(dom), delimiter="\t")}; n = collections.Counter(); ids = {}
    with open(om, "w") as o:
        print("monomer", "end", "edits", "search", sep="\t", file=o)
        for x in csv.DictReader(gzip.open(rd, "rt"), delimiter="\t"):
            if x["region"] != "PHR": continue
            q = x["sequence"]; d = [edlib.align(z, E[x["end"]], mode="HW", task="distance", k=60)["editDistance"] for z in (q, q.translate(comp)[::-1])]; d = min((v if v >= 0 else 61) for v in d); n["monomers"] += 1; n["own edits above 10"] += d > 10
            print(x["monomer"], x["end"], d, ids.setdefault((q, d), len(ids)) if d <= 10 else ".", sep="\t", file=o)
    open(og, "w").writelines(f"{i}\t{q}\t{d + 8}\n" for (q, d), i in ids.items()); print(dict(n), len(ids), "different monomers to search", file=sys.stderr)
else:
    m, g, out = sys.argv[2:]; K = list(csv.DictReader(open(m), delimiter="\t")); own = {k["search"]: int(k["edits"]) for k in K if k["search"] != "."}; D = collections.defaultdict(list)
    for l in open(g): i, c, d, _ = l.split("\t"); D[i].append((c, max(int(d) - own[i], 0)))
    assert all(D[i] and min(e for _, e in D[i]) == 0 for i in own), "a monomer without its own place"
    with open(out, "w") as o:
        print("monomer", "end", "edits", "extra", sep="\t", file=o)
        for k in K: print(k["monomer"], k["end"], k["edits"], ",".join(f"{c}:{e}" for c, e in sorted(D[k["search"]])) if k["search"] != "." else ".", sep="\t", file=o)
