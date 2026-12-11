#!/usr/bin/env python3
"""Summarize mash_screen_chm13.sbatch: per flank, the fraction of its sketch hashes shared with its own CHM13 chromosome
and with the best other chromosome (flanks absent from a screen output share 0 hashes), then per arm the median best-other
fraction and its rank among the 48 arms (1 = most shared). Reported on all flanks of the screen and on the subset in a
PAF list (final.list, flank name = the PAF name after 'all-vs-').
usage: mash_screen_summary.py SCREEN_DIR FINAL_LIST OUT_PREFIX"""
import glob, os, re, statistics as st, sys
sd, final_list, out = sys.argv[1:4]
log = lambda m: print(m, flush=True)
names = []
for f in sorted(glob.glob(f"{sd}/chunk*.names.txt"), key=lambda p: int(re.search(r"chunk(\d+)", p).group(1))):
    names += open(f).read().split()
log(f"{len(names)} flanks in {sd}, {len(set(names))} distinct")
frac = {n: {} for n in names}
files = glob.glob(f"{sd}/chunk*.chr*.tsv")
for f in files:
    chrom = re.search(r"\.(chr[^.]+)\.tsv$", f).group(1)
    for line in open(f):
        ident, shared, mult, p, q = line.rstrip("\n").split("\t")[:5]
        a, b = map(int, shared.split("/"))
        frac[q][chrom] = a / b
chroms = sorted({re.search(r"\.(chr[^.]+)\.tsv$", f).group(1) for f in files})
log(f"{len(files)} screen files, {len(chroms)} chromosomes: {' '.join(chroms)}")
assert len(files) == 25 * len(glob.glob(f"{sd}/chunk*.names.txt")), "missing screen files"
key = lambda n: re.sub(r"[#:\-]", "_", n)
final = {os.path.basename(l.strip()).split("all-vs-")[1][:-len(".paf.gz")] for l in open(final_list) if l.strip()}
log(f"final list: {len(final)} flanks; matched in screen: {sum(key(n) in final for n in names)}")
rows = []
for n in names:
    arm = re.search(r"_(chr[0-9XYM]+)_(p|q)arm$", n)
    chrom, armname = arm.group(1), f"{arm.group(1)}_{arm.group(2)}"
    own = frac[n].get(chrom, 0.0)
    other = max((v for c, v in frac[n].items() if c not in (chrom, "chrM")), default=0.0)
    rows.append((n, armname, own, other, key(n) in final))
with open(f"{out}.flanks.tsv", "w") as fo:
    fo.write("flank\tarm\town_fraction\tbest_other_fraction\tin_final\n")
    for r in rows: fo.write(f"{r[0]}\t{r[1]}\t{r[2]:.4f}\t{r[3]:.4f}\t{int(r[4])}\n")
with open(f"{out}.summary.tsv", "w") as fo:
    fo.write("set\tflanks\town_median\tbest_other_median\tbest_other_q75\tother_gt_own\tother_gt_own_pct\n")
    for label, sel in (("all", rows), ("final", [r for r in rows if r[4]])):
        o = [r[2] for r in sel]; b = [r[3] for r in sel]; g = sum(r[3] > r[2] for r in sel)
        fo.write(f"{label}\t{len(sel)}\t{st.median(o):.3f}\t{st.median(b):.3f}\t{st.quantiles(b, n=4)[2]:.3f}\t{g}\t{100 * g / len(sel):.1f}\n")
        log(f"{label}: {len(sel)} flanks, own median {st.median(o):.3f}, best-other median {st.median(b):.3f}, best other > own {g} ({100 * g / len(sel):.1f}%)")
        arms = {}
        for r in sel: arms.setdefault(r[1], []).append(r[3])
        med = sorted(((st.median(v), a, len(v)) for a, v in arms.items()), reverse=True)
        with open(f"{out}.arms.{label}.tsv", "w") as fa:
            fa.write("rank\tarm\tflanks\tbest_other_median\n")
            for k, (m, a, c) in enumerate(med, 1): fa.write(f"{k}\t{a}\t{c}\t{m:.3f}\n")
        log(f"{label}: {len(med)} arms; top 7 " + ", ".join(f"{a} {m:.3f}" for m, a, c in med[:7]))
        for a in ("chr3_p", "chr14_q", "chr11_q", "chr2_p", "chr18_q", "chr5_p", "chr8_q"):
            k = [x[1] for x in med].index(a) + 1
            log(f"{label}: {a} rank {k} of {len(med)}, median {med[k - 1][0]:.3f}")
