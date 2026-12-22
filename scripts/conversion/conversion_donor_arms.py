#!/usr/bin/env python3
"""Donor arms of the converted 2 kb bins (rule of conversion_scan.py, integer counts, exact fractions).
scan:   conversion_donor_arms.py LIST KEEP|- OUT      one row per converted bin: every arm whose median divergence is the lowest one, and every arm that passes the 0.25% threshold
reduce: conversion_donor_arms.py reduce TRACTS.tsv.xz OUT.tsv SCAN_OUTPUT...      one row per tract: the arms that pass in all its bins, or in most of them when no arm passes in all"""
import gzip, sys, time
from fractions import Fraction as F
import numpy as np
if sys.argv[1] == "reduce":
    import collections, csv, lzma
    B = {(r["target"], int(r["bin"])): r["passing"].split(",") for f in sys.argv[4:] for r in csv.DictReader(open(f), delimiter="\t")}; n = one = 0
    with open(sys.argv[3], "w") as o:
        o.write("target\tstart\tarms\tpass_in_all_bins\n")
        for t in csv.DictReader(lzma.open(sys.argv[2], "rt"), delimiter="\t"):
            L = [B[t["target"], b] for b in range(int(t["start"]) // 2000, -(-int(t["end"]) // 2000))]; c = collections.Counter(a for x in L for a in x); m = max(c.values()); n += 1; one += m == len(L)
            o.write(f"{t['target']}\t{t['start']}\t{','.join(sorted(a for a in c if c[a] == m))}\t{int(m == len(L))}\n")
    sys.exit(print(f"{len(B)} converted bins, {n} tracts, {one} with an arm that passes in all bins"))
lst, keepf, out = sys.argv[1:]; BIN = 2000; D = F(1, 400)
keep = None if keepf == "-" else set(open(keepf).read().split()); T0 = time.time()
arm = lambda n: n[n.rindex("_chr") + 1:]
DEL = str.maketrans("", "", "0123456789"); SP = str.maketrans("=XIDM", "     ")
o = open(out, "w"); o.write("target\tbin\tn_al\tarm\ttied\tpassing\tn_arms\n"); nrec = nskip = 0
for p in open(lst).read().split():
    best = {}; tgt = None
    with gzip.open(p, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t"); q = f[0]
            if keep is not None and q not in keep: nskip += 1; continue
            tgt = f[5]; L = int(f[6])
            if q == tgt: continue
            cg = next(x for x in f[12:] if x.startswith("cg:Z:"))[5:]; nrec += 1
            op = np.frombuffer(cg.translate(DEL).encode(), dtype="S1"); n = np.array(cg.translate(SP).split(), dtype=np.int64)
            if (op == b"M").any(): sys.exit("FATAL M in CIGAR")
            k = op != b"I"; op, n = op[k], n[k]
            t = np.concatenate(([0], np.cumsum(n))) + int(f[7])
            if t[-1] != int(f[8]): sys.exit(f"FATAL CIGAR end {t[-1]} against {f[8]}")
            isx, isa = (op == b"X").astype(np.int64), (op != b"D").astype(np.int64)
            cx, ca = np.concatenate(([0], np.cumsum(n * isx))), np.concatenate(([0], np.cumsum(n * isa)))
            b0, b1 = int(t[0]) // BIN, (int(t[-1]) - 1) // BIN
            B = np.clip(np.arange(b0, b1 + 2) * BIN, t[0], t[-1]); i = np.minimum(np.searchsorted(t, B, "right") - 1, len(n) - 1)
            X = np.diff(cx[i] + (B - t[i]) * isx[i]); A = np.diff(ca[i] + (B - t[i]) * isa[i])
            for b, a, x in zip(range(b0, b1 + 1), A.tolist(), X.tolist()):
                d = best.setdefault(b, {}); c = d.get(q)
                if c is None or a > c[0]: d[q] = (a, x)
    me = arm(tgt)
    for b in range((L + BIN - 1) // BIN):
        size = min(BIN, L - b * BIN); g = {}
        for q, (a, x) in best.get(b, {}).items():
            if 4 * a >= 3 * size: g.setdefault(arm(q), []).append((x / a, x, a))
        for v in g.values(): v.sort()
        al = g.pop(me, []); g = {y: v for y, v in g.items() if len(v) >= 20}
        if len(al) < 20 or not g: continue
        fr = lambda v: F(v[len(v) // 2][1], v[len(v) // 2][2]); m = {y: fr(v) for y, v in g.items()}; A = fr(al); lo = min(m.values())
        if A - lo < D: continue
        o.write(f"{tgt}\t{b}\t{len(al)}\t{me}\t{','.join(sorted(y for y in m if m[y] == lo))}\t{','.join(sorted(y for y in m if A - m[y] >= D))}\t{len(m)}\n")
o.close(); print(f"records {nrec} skipped {nskip} seconds {time.time() - T0:.0f}")
