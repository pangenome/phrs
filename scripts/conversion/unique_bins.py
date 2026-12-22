#!/usr/bin/env python3
"""Share of 31-mers of every 2 kb bin that occur once in the whole window (both strands), to separate exchange from copy-number change in repeats.
Output per arm and 2 kb bin of telomere distance (as in two_way_scan.py): windows, and windows with at least 90, 95 and 99% single 31-mers.
usage: samtools faidx FASTA REGIONS | unique_bins.py OUT"""
import sys, time, numpy as np
K, BIN = 31, 2000; T = {}; n = 0; T0 = time.time(); code = np.full(256, 255, np.uint8)
for i, c in enumerate(b"ACGT"): code[c] = code[c + 32] = i


def window(name, s):
    x = code[np.frombuffer(s, np.uint8)]; L = len(x); m = L - K + 1; f = np.zeros(m, np.uint64); r = np.zeros(m, np.uint64); y = x.astype(np.uint64)
    for i in range(K): f = f << np.uint64(2) | y[i:i + m] & np.uint64(3); r = r << np.uint64(2) | np.uint64(3) - (y[K - 1 - i:K - 1 - i + m] & np.uint64(3))
    bad = np.convolve(x == 255, np.ones(K, int), "valid") > 0; c = np.minimum(f, r); _, inv, cnt = np.unique(c, return_inverse=True, return_counts=True); one = (cnt[inv] == 1) & ~bad
    arm = name[name.rindex("_chr") + 1:]
    for b in range((L + BIN - 1) // BIN):
        size = min(BIN, L - b * BIN); v = one[b * BIN:b * BIN + size]
        if not len(v): continue
        td = b * BIN + size // 2 if arm.endswith("parm") else L - 1 - (b * BIN + size // 2); z = T.setdefault((arm, td // BIN), [0, 0, 0, 0]); u = v.mean(); z[0] += 1; z[1] += u >= .9; z[2] += u >= .95; z[3] += u >= .99


name = None; buf = []
for l in sys.stdin.buffer:
    if l.startswith(b">"):
        if name: window(name, b"".join(buf)); n += 1
        name = l[1:].split()[0].decode(); buf = []
    else: buf.append(l.strip())
if name: window(name, b"".join(buf)); n += 1
with open(sys.argv[1], "w") as o:
    o.write("arm\ttelomere_bin\twindows\tunique90\tunique95\tunique99\n")
    for (a, b), z in sorted(T.items()): o.write(f"{a}\t{b}\t" + "\t".join(map(str, map(int, z))) + "\n")
print(f"{n} windows, {len(T)} cells, {time.time() - T0:.0f} s")
