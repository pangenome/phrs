#!/usr/bin/env python3
"""One row per read pair (fragment) of the 1000 Genomes reads that carries a k-mer of set L (10p-type side) and a k-mer of set R (18p-type side) of the HG01884 maternal 18p junction.
Columns: person, reference chromosomes of the reads, lowest MAPQ, nearest L k-mer start (contig), nearest R k-mer start (contig), span between them, tight (L start >= 42,857 and R start <= 43,139: the pair lies within 280 bp of the junction 42,937-43,069).
usage: proof_tubb8_junction_fragments.py L.tsv R.tsv OUT.tsv NAME=BAM [NAME=BAM ...]   (L offset 0 = contig 42,357, R offset 0 = contig 43,039)"""
import collections, importlib.util, sys, time
import pysam
jk = importlib.util.module_from_spec(s := importlib.util.spec_from_file_location("jk", __file__.rsplit("/", 1)[0] + "/junction_kmers.py")); s.loader.exec_module(jk)
load = lambda p: {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(p).read().splitlines()[1:]}
L, R = load(sys.argv[1]), load(sys.argv[2]); LO, RO = 42357, 43039
print(f"[{time.strftime('%F %T')}] L {len(L)} k-mers, R {len(R)} k-mers", file=sys.stderr)
with open(sys.argv[3], "w") as out:
    out.write("person\tchromosomes\tmin_mapq\tL_start\tR_start\tspan\ttight\n")
    for nb in sys.argv[4:]:
        who, bam = nb.split("=", 1); fr = collections.defaultdict(lambda: {"L": set(), "R": set(), "chr": set(), "q": 99}); n = 0
        for r in pysam.AlignmentFile(bam).fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary or not r.query_sequence: continue
            n += 1; ks = set(jk.canon_kmers(r.query_sequence, 31)); l = [L[k] for k in ks if k in L]; rr = [R[k] for k in ks if k in R]
            if l or rr: f = fr[r.query_name]; f["L"].update(l); f["R"].update(rr); f["chr"].add(r.reference_name); f["q"] = min(f["q"], r.mapping_quality)
        both = [f for f in fr.values() if f["L"] and f["R"]]; tight = 0
        for f in sorted(both, key=lambda f: (min(f["R"]) + RO) - (max(f["L"]) + LO)):
            ls, rs = max(f["L"]) + LO, min(f["R"]) + RO; t = ls >= 42857 and rs <= 43139; tight += t
            out.write(f"{who}\t{','.join(sorted(f['chr']))}\t{f['q']}\t{ls}\t{rs}\t{rs - ls}\t{int(t)}\n")
        print(f"[{time.strftime('%F %T')}] {who}: {n} reads, {len(fr)} fragments with an L or R k-mer, {len(both)} with both, {tight} tight", file=sys.stderr)
