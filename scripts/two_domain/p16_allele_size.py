#!/usr/bin/env python3
"""16p subtelomeric allele-size polymorphism (Wilkie et al. 1991; Flint et al. 1997; Mefford & Trask 2002: the largest and
smallest 16p alleles differ by about 260 kb and the long form accounts for about 30% of alleles), measured directly.

Allele size = distance from the 16p telomere (start of the telomere-trimmed 5 Mb flank) to the start of a unique CHM13 landmark,
POLR3K (the first unique gene in CHM13 16p) and, as a check, the first 5 kb of LUC7L (beyond the alpha-globin cluster).
Hits: p16_anchor_map.sbatch (minimap2 -cx asm5, flanks as queries); per flank and anchor the hit with most matching bases that
covers >= 90% of the anchor at >= 95% identity on the + strand. Flanks of the 33 ends excluded for assembly errors are dropped.

Two classes: the widest gap between consecutive sorted sizes inside the 5th-95th percentile range splits short and long alleles.
Reported: class sizes and medians, long-allele fraction, difference of the class medians, genotypes of individuals with both
haplotypes measured, Hardy-Weinberg exact test (Wigginton et al. 2005), and the agreement with the PHR length of the same
haplotype in the final PHR set (PHR = extent of sequence shared with other chromosomes, capped at the 500 kb flank).
usage: p16_allele_size.py ANCHOR_HITS_PAF FLANKS16P_TSV REMOVE33_TXT FINAL_CALLS_TSV OUT_PREFIX"""
import collections, csv, math, re, statistics as st, sys

paf, flk, rem, calls, out = sys.argv[1:6]
key = lambda n: re.sub(r"-\d+(_chr\d+_[pq]arm)$", r"\1", n)  # sample#hap#contig:start_chrN_parm (flank end differs: 500 kb vs 5 Mb)
removed = {key(l.strip()) for l in open(rem) if l.strip()}
flanks = [l.split("\t")[0] for l in open(flk)]
keep = [f for f in flanks if key(f) not in removed]
print(f"16p flanks {len(flanks)}, removed (33 wrong ends) {len(flanks) - len(keep)}, kept {len(keep)}")
best = {}
for l in open(paf):
    c = l.split("\t"); q, s, t = c[0], c[4], c[5]
    qs, tl, ts, te, m, al = int(c[2]), int(c[6]), int(c[7]), int(c[8]), int(c[9]), int(c[10])
    if s != "+" or (te - ts) / tl < 0.9 or m / al < 0.95: continue
    if (q, t) not in best or m > best[(q, t)][1]: best[(q, t)] = (qs - ts, m)  # telomere distance of the anchor start
dist = {a: {f: best[(f, a)][0] for f in keep if (f, a) in best} for a in ("POLR3K", "LUC7L5p")}
for a, d in dist.items(): print(f"{a}: placed in {len(d)} of {len(keep)} flanks")
phr = {}
for r in csv.DictReader(open(calls), delimiter="\t"):
    if r["seq"].endswith("_chr16_parm"):
        phr[key(r["seq"])] = 0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])
d = dist["POLR3K"]; v = sorted(d.values()); n = len(v)
lo, hi = v[int(0.05 * (n - 1))], v[int(0.95 * (n - 1))]
gaps = [(v[i + 1] - v[i], i) for i in range(n - 1) if lo <= v[i] and v[i + 1] <= hi]
g, i = max(gaps); split = (v[i] + v[i + 1]) / 2
short = [x for x in v if x < split]; long_ = [x for x in v if x >= split]
q = len(long_) / n
print(f"POLR3K distance (kb): min {v[0]/1e3:.1f}, max {v[-1]/1e3:.1f}; widest gap {g/1e3:.1f} kb between {v[i]/1e3:.1f} and {v[i+1]/1e3:.1f} (split {split/1e3:.1f})")
print(f"short n {len(short)} median {st.median(short)/1e3:.1f} kb (range {short[0]/1e3:.1f}-{short[-1]/1e3:.1f}); long n {len(long_)} median {st.median(long_)/1e3:.1f} kb (range {long_[0]/1e3:.1f}-{long_[-1]/1e3:.1f})")
print(f"long-allele fraction {q:.3f}; difference of class medians {(st.median(long_) - st.median(short))/1e3:.1f} kb; largest minus smallest {(v[-1] - v[0])/1e3:.1f} kb")
for a in ("LUC7L5p",):
    both = [f for f in d if f in dist[a]]
    diff = [dist[a][f] - d[f] for f in both]
    print(f"{a} minus POLR3K distance over {len(both)} flanks: median {st.median(diff)/1e3:.1f} kb (CHM13 {(182837 - 39992)/1e3:.1f} kb); "
          f"class agreement {sum((dist[a][f] - st.median(diff) >= split) == (d[f] >= split) for f in both)} of {len(both)}")
ind = collections.defaultdict(dict)
for f, x in d.items():
    s, h = f.split("#")[:2]; ind[s][h] = x >= split
geno = collections.Counter("".join(sorted("L" if b else "S" for b in hs.values())) for hs in ind.values() if len(hs) == 2)
nSS, nLS, nLL = geno["SS"], geno["LS"], geno["LL"]; N = nSS + nLS + nLL
def hwe_exact(het, hom1, hom2):  # Wigginton, Cutler and Abecasis 2005
    rare = 2 * min(hom1, hom2) + het; n = het + hom1 + hom2
    probs = [0.0] * (rare + 1); mid = rare * (2 * n - rare) // (2 * n)
    if (mid % 2) != (rare % 2): mid += 1
    probs[mid] = 1.0; hom_r = (rare - mid) // 2; hom_c = n - mid - hom_r
    for h in range(mid, 1, -2):
        probs[h - 2] = probs[h] * h * (h - 1) / (4.0 * (hom_r + 1) * (hom_c + 1)); hom_r += 1; hom_c += 1
    hom_r = (rare - mid) // 2; hom_c = n - mid - hom_r
    for h in range(mid, rare - 1, 2):
        probs[h + 2] = probs[h] * 4.0 * hom_r * hom_c / ((h + 2) * (h + 1)); hom_r -= 1; hom_c -= 1
    tot = sum(probs); return min(1.0, sum(p for p in probs if p <= probs[het]) / tot)
qq = (2 * nLL + nLS) / (2 * N)
print(f"individuals with both haplotypes {N}: short/short {nSS}, short/long {nLS}, long/long {nLL}; long fraction among them {qq:.3f}; "
      f"heterozygosity observed {nLS / N:.3f}, expected {2 * qq * (1 - qq):.3f}; Hardy-Weinberg exact p {hwe_exact(nLS, nSS, nLL):.3g}")
pl = [(d[f], phr[key(f)]) for f in d if key(f) in phr]
agree = sum((x >= split) == (p >= 128000) for x, p in pl)
print(f"PHR length of the same haplotype (final set, 16p): {len(pl)} flanks; long allele vs PHR >= 128 kb agree in {agree} of {len(pl)}")
for lab, sel in (("short", lambda x: x < split), ("long", lambda x: x >= split)):
    ps = [p for x, p in pl if sel(x)]; print(f"  {lab} alleles: PHR median {st.median(ps)/1e3:.0f} kb, range {min(ps)/1e3:.0f}-{max(ps)/1e3:.0f}")
with open(f"{out}.tsv", "w") as o:
    o.write("flank\tsample\thaplotype\tdist_POLR3K\tdist_LUC7L5p\tallele\tphr_length_final\n")
    for f in keep:
        s, h = f.split("#")[:2]; x = d.get(f)
        o.write(f"{f}\t{s}\t{h}\t{x if x is not None else 'NA'}\t{dist['LUC7L5p'].get(f, 'NA')}\t"
                f"{'NA' if x is None else ('long' if x >= split else 'short')}\t{phr.get(key(f), 'NA')}\n")
print(f"wrote {out}.tsv")
