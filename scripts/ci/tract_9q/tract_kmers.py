#!/usr/bin/env python3
"""Alignment-free check of tract_scan.py: per flank, the share of the tract's 31-mers it contains (both strands) and the share of 1 kb tract windows with >= 30% of their 31-mers.
usage: tract_kmers.py tract.fa flanks.fa OUT.tsv"""
import sys, numpy as np
K = 31; code = np.full(256, 4, np.uint8)
for i, b in enumerate("ACGT"): code[ord(b)] = code[ord(b.lower())] = i
def kmers(s):  # canonical 31-mers in order, max value where a base is not ACGT
    c = code[np.frombuffer(s.encode(), np.uint8)]; n = len(c) - K + 1; f = np.zeros(n, np.uint64); r = np.zeros(n, np.uint64); bad = np.zeros(n, bool)
    for j in range(K):
        x = c[j:j + n]; bad |= x == 4; y = (x & 3).astype(np.uint64); f = (f << np.uint64(2)) | y; r |= (np.uint64(3) - y) << np.uint64(2 * j)
    k = np.minimum(f, r); k[bad] = np.iinfo(np.uint64).max; return k
def fasta(p):
    n, s = None, []
    for l in open(p):
        if l[0] == ">":
            if n: yield n, "".join(s)
            n, s = l[1:].split()[0], []
        else: s.append(l.strip())
    yield n, "".join(s)
t = kmers(next(fasta(sys.argv[1]))[1]); w = np.arange(len(t)) // 1000; out = open(sys.argv[3], "w"); out.write("target\tlength\tN\tkmer_share\twindows_present\n"); c = 0
for n, s in fasta(sys.argv[2]):
    h = np.isin(t, kmers(s)); ws = np.bincount(w, h) / np.bincount(w)
    out.write(f"{n}\t{len(s)}\t{s.upper().count('N')}\t{h.mean():.4f}\t{(ws >= .3).mean():.4f}\n"); c += 1
print(f"{len(t)} tract 31-mers, {len(np.unique(t))} distinct; {c} sequences")
