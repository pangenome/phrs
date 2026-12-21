#!/usr/bin/env python3
"""Where the fragment of a copy that GENECONV flags is found: for each flagged copy and its fragment (alignment columns),
the copies of every arm with no difference from it over the fragment, and its median divergence to the copies of every arm
inside and outside the fragment. A copy is compared when it has a base in at least 80% of the columns of the part.
Counts are given with gaps ignored and with a gap against a base counted as a difference, and without the copies of the
flagged copy's own haplotype.
usage: geneconv_flagged_copy_arms.py MSA.fa[.xz] FRAGMENTS.tsv OUT.tsv   (FRAGMENTS: copy, first column, last column, 1-based)"""
import collections, csv, lzma, statistics as st, sys, time
msa, frag, out = sys.argv[1:4]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
seqs, n = {}, None
for l in (lzma.open(msa, "rt") if msa.endswith(".xz") else open(msa)):
    l = l.strip()
    if l.startswith(">"): n = l[1:]; seqs[n] = []
    else: seqs[n].append(l.upper())
seqs = {k: "".join(v) for k, v in seqs.items()}; L = len(next(iter(seqs.values()))); arm = lambda k: k.split("_")[0]; hap = lambda k: "_".join(k.split("_")[1:3])
if {len(v) for v in seqs.values()} != {L}: sys.exit("FATAL rows of different length")
log(f"inputs: {msa} ({len(seqs)} copies, {L} columns, per arm {dict(collections.Counter(arm(k) for k in seqs))}), {frag}, out {out}")
def cmp(a, b, cols):
    base = sum(b[i] in "ACGT" for i in cols); x = sum(a[i] != b[i] for i in cols if a[i] in "ACGT" and b[i] in "ACGT"); n = sum(a[i] in "ACGT" and b[i] in "ACGT" for i in cols)
    g = sum((a[i] in "ACGT") != (b[i] in "ACGT") for i in cols); return base, x, n, g
with open(out, "w") as f:
    f.write("copy\town_arm\tpart\tfirst_column\tlast_column\tarm\tcopies_compared\tmedian_divergence_pct\tidentical\tidentical_gaps_count\tidentical_other_haplotypes\n")
    for r in csv.DictReader(open(frag), delimiter="\t"):
        k, lo, hi = r["copy"], int(r["first_column"]) - 1, int(r["last_column"]); s = seqs[k]
        for part, cols in (("fragment", range(lo, hi)), ("rest", [i for i in range(L) if not lo <= i < hi])):
            per = collections.defaultdict(list)
            for o, t in seqs.items():
                if o == k: continue
                base, x, n, g = cmp(s, t, cols)
                if base >= 0.8 * len(cols) and n: per[arm(o)].append((x / n, x == 0, x == 0 and g == 0, x == 0 and hap(o) != hap(k)))
            for a in sorted(per):
                v = per[a]; f.write(f"{k}\t{arm(k)}\t{part}\t{cols[0] + 1}\t{cols[-1] + 1}\t{a}\t{len(v)}\t{100 * st.median(z[0] for z in v):.2f}\t{sum(z[1] for z in v)}\t{sum(z[2] for z in v)}\t{sum(z[3] for z in v)}\n")
            log(f"{k} {part}: {sum(len(v) for v in per.values())} copies compared on {len(per)} arms")
log("done")
