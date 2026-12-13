#!/usr/bin/env python3
"""IG, TR and HLA loci of CHM13 (RefSeq Liftoff v5.2) and their 20 kb flanking anchors, as BED and FASTA inputs for immune_mask.sh.
A locus = genes of one family (IG V/D/J/C segments and their pseudogenes by gene_biotype, TR the same, HLA-* names) on one chromosome,
joined when closer than 1.5 Mb (IGK: the proximal and the inverted distal copy, 1.07 Mb apart, are one locus), kept when it holds >= 20 genes (the orphons, 1-10 genes, are not rearranged and stay unmasked).
usage: immune_loci.py GFF3.gz OUT_DIR   out: loci.bed (CHM13, 0-based, name locus), anchors.bed (locus_L / locus_R, 20 kb just outside),
genes.bed (one row per gene, name locus|gene); log on stderr.
"""
import collections, gzip, os, re, sys
G, O = sys.argv[1:3]; os.makedirs(O, exist_ok=True); A = 20_000
g = collections.defaultdict(list); n_all = 0
for l in gzip.open(G, "rt"):
    x = l.split("\t")
    if len(x) < 9 or x[2] != "gene": continue
    m = re.search(r"Name=([^;]+)", x[8]) or re.search(r"gene=([^;]+)", x[8]); b = re.search(r"gene_biotype=([^;\n]+)", x[8])
    if not m or not b: continue
    n, bt = m.group(1), b.group(1)
    if re.match(r"(IG[HKL]|TR[ABDG])", n) and bt in ("V_segment", "D_segment", "J_segment", "C_region", "V_segment_pseudogene", "J_segment_pseudogene", "C_region_pseudogene"): fam = n[:3] if n[:2] == "IG" else "TR"
    elif n.startswith("HLA-"): fam = "HLA"
    else: continue
    g[(x[0], fam)].append((int(x[3]) - 1, int(x[4]), n)); n_all += 1
print(f"{n_all} IG/TR/HLA genes in {G}", file=sys.stderr)
with open(f"{O}/loci.bed", "w") as fl, open(f"{O}/anchors.bed", "w") as fa, open(f"{O}/genes.bed", "w") as fg:
    for (c, fam), v in sorted(g.items()):
        v.sort(); cl = [[v[0]]]
        for s in v[1:]: (cl[-1].append(s) if s[0] - max(e for _, e, _ in cl[-1]) < 1_500_000 else cl.append([s]))
        for k in cl:
            s, e = k[0][0], max(e for _, e, _ in k)
            if len(k) < 20: print(f"skip {c} {fam} {s}-{e}: {len(k)} genes (orphons)", file=sys.stderr); continue
            name = f"{fam}_{c}_{s // 1_000_000}Mb"; fl.write(f"{c}\t{s}\t{e}\t{name}\n")
            fa.write(f"{c}\t{s - A}\t{s}\t{name}_L\n{c}\t{e}\t{e + A}\t{name}_R\n")
            for a, b, n in k: fg.write(f"{c}\t{a}\t{b}\t{name}|{n}\n")
            print(f"locus {name}: {c}:{s}-{e} ({(e - s) / 1e6:.2f} Mb), {len(k)} genes", file=sys.stderr)
