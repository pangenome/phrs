#!/usr/bin/env python3
"""Recombination rates of fixed segmental-duplication pairs (Liu et al. 2026 bioRxiv 10.64898/2026.12.02.769845, Supplementary
Table 7: CHM13v2.0 coordinates of both copies, population recombination rate of each copy, pDist) by how many copies lie in a
CHM13 PHR of our final call: both, one, none but a copy in the terminal 500 kb of a chromosome, none and interstitial.
Statistic per pair: mean of the two copies' rates. Pairs that share a copy are not independent, so pairs are grouped into
clusters (connected components of pairs whose copies overlap on the same chromosome) and every comparison of group medians is
tested with a cluster bootstrap: clusters resampled with replacement (B replicates), 95% interval of the difference of group
medians, one-sided p = (1 + replicates with difference <= 0) / (1 + B).
usage: liu2026_sd_pair_rates.py MEDIA1_XLSX CHM13_CALLS_TSV B SEED"""
import collections, random, re, statistics as st, sys
import openpyxl
xl, calls, B, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
phr = collections.defaultdict(list); size = {}
for l in open(calls):
    f = l.rstrip("\n").split("\t")
    if not f[0].startswith("CHM13#"): continue
    m = re.match(r"CHM13#0#(chr\w+):(\d+)-(\d+)_", f[0]); c = m.group(1)
    if f[1] == "qarm": size[c] = int(m.group(3))
    if f[3] != ".": s = int(m.group(2)) - 1; phr[c].append((s + int(f[3]), s + int(f[4])))
inphr = lambda c, a, b: any(min(b, y) - max(a, x) > 0 for x, y in phr[c])
near = lambda c, a, b: c in size and (a < 500000 or b > size[c] - 500000)
rows = list(openpyxl.load_workbook(xl, read_only=True)["S7"].iter_rows(values_only=True))
if not str(rows[0][0]).startswith("Supplementary Table 7"): sys.exit(f"FATAL sheet S7 title: {rows[0][0]}")
P = []; skipped = 0
for r in rows[2:]:
    if r[0] is None: continue
    if r[14] is None or r[15] is None: skipped += 1; continue
    a, b = (r[0], int(r[1]), int(r[2])), (r[3], int(r[4]), int(r[5])); n = inphr(*a) + inphr(*b)
    g = {2: "both", 1: "one"}.get(n) or ("none_end" if near(*a) or near(*b) else "none_interstitial")
    P.append({"a": a, "b": b, "g": g, "rate": (r[14] + r[15]) / 2, "pdist": r[12]})
print(f"pairs {len(P)} (skipped without both rates {skipped}); CHM13 PHR intervals {sum(map(len, phr.values()))}")
parent = list(range(len(P)))
def find(i):
    while parent[i] != i: parent[i] = parent[parent[i]]; i = parent[i]
    return i
iv = collections.defaultdict(list)
for i, p in enumerate(P):
    for c, s, e in (p["a"], p["b"]): iv[c].append((s, e, i))
for c, v in iv.items():
    v.sort(); end = -1; last = None
    for s, e, i in v:
        if last is not None and s < end: parent[find(i)] = find(last)
        if e > end: end, last = e, i
cl = collections.defaultdict(list)
for i in range(len(P)): cl[find(i)].append(i)
C = list(cl.values())
print(f"clusters {len(C)}")
G = ["both", "one", "none_end", "none_interstitial"]
for g in G:
    v = [p for p in P if p["g"] == g]
    print(f"{g}: pairs {len(v)}, clusters {len({find(i) for i, p in enumerate(P) if p['g'] == g})}, "
          f"median rate {st.median(p['rate'] for p in v):.3e}, median pDist {st.median(p['pdist'] for p in v):.4f}")
rng = random.Random(seed)
def med(idx, g):
    v = [P[i]["rate"] for i in idx if P[i]["g"] == g]
    return st.median(v) if v else None
obs = {g: med(range(len(P)), g) for g in G}
boot = collections.defaultdict(list)
for _ in range(B):
    idx = [i for c in (rng.choice(C) for _ in C) for i in c]
    m = {g: med(idx, g) for g in G}
    for x, y in (("both", "one"), ("one", "none_end"), ("both", "none_end"), ("none_end", "none_interstitial"), ("both", "none_interstitial"), ("one", "none_interstitial")):
        if m[x] is not None and m[y] is not None: boot[(x, y)].append(m[x] - m[y])
for (x, y), d in boot.items():
    d.sort(); n = len(d)
    print(f"{x} - {y}: observed {obs[x] - obs[y]:.3e}, 95% cluster-bootstrap interval {d[int(0.025 * n)]:.3e} to {d[int(0.975 * n)]:.3e}, "
          f"one-sided p {(1 + sum(v <= 0 for v in d)) / (1 + n):.2g} ({n} of {B} replicates with both groups)")
