#!/usr/bin/env python3
"""Fewest transfers of a copy between arms that the tree of a gene family needs (neighbour joining on p-distances, gaps missing, as the published trees).
Internal branches shorter than two substitutions are collapsed and every polytomy is resolved in the way that needs fewest transfers. If each arm was founded by ONE copy, a family on k arms needs k - 1.
usage: copy_tree_transfers.py FAMILY_f8192_units.fa[.xz] ... (alignments of duplicon_monophyly.py, names ARM_SAMPLE_HAP_uN) > TSV"""
import itertools, lzma, os, sys
import numpy as np
CODE = np.full(256, 4, np.int8)
for i, c in enumerate("ACGT"): CODE[ord(c)] = CODE[ord(c.lower())] = i


def fasta(p):
    n, s = [], []
    for l in lzma.open(p, "rt") if p.endswith("xz") else open(p):
        if l[0] == ">": n.append(l[1:].split()[0]); s.append([])
        else: s[-1].append(l.strip())
    return n, np.array([CODE[np.frombuffer("".join(x).encode(), np.uint8)] for x in s])


def distances(M):
    p = (M < 4).astype(np.float32); n = p @ p.T; e = sum((lambda h: h @ h.T)((M == c).astype(np.float32)) for c in range(4))
    if n.min() < 100: return None
    return ((n - e) / n).astype(float)


def nj(D):
    "children with branch lengths per internal node, and the root"
    n = len(D); W = np.zeros((2 * n, 2 * n)); W[:n, :n] = D; act = list(range(n)); ch = {}; new = n
    while len(act) > 2:
        m = len(act); ix = np.array(act); S = W[np.ix_(ix, ix)]; r = S.sum(1); Q = (m - 2) * S - r[:, None] - r[None]; np.fill_diagonal(Q, np.inf)
        i, j = divmod(int(Q.argmin()), m); a, b, d = act[i], act[j], S[i, j]; la = d / 2 + (r[i] - r[j]) / (2 * (m - 2)); ch[new] = [(a, la), (b, d - la)]
        W[new, ix] = W[ix, new] = (W[a, ix] + W[b, ix] - d) / 2; act = [x for x in act if x not in (a, b)] + [new]; new += 1
    e = W[act[0], act[1]]; ch[new] = [(act[0], e), (act[1], e)]  # the root lies on the last edge, both sides carry its whole length for the collapse
    return ch, new


def transfers(ch, root, arm, shortest):
    n = len(arm); kids = lambda x: [k for c, l in ch[x] for k in (kids(c) if c >= n and l < shortest else [c])]
    def down(x):
        if x < n: return frozenset([arm[x]]), 0
        R = [down(c) for c in kids(x)]; cost = sum(c for _, c in R); S = [s for s, _ in R]; L = sorted(set().union(*S))
        for k in range(1, len(L) + 1):
            H = [h for h in itertools.combinations(L, k) if all(s & set(h) for s in S)]
            if H: return frozenset().union(*H), cost + k - 1
    return down(root)[1]


if __name__ == "__main__":
    sys.setrecursionlimit(10000); print("family\tcopies\tarms\tone_copy_per_arm\tfewest_transfers\tfewest_transfers_no_collapse\tfewest_transfers_collapsed_below_6")
    for p in sys.argv[1:]:
        n, M = fasta(p); arm = [x.split("_")[0] for x in n]; k = len(set(arm)); D = distances(M)
        if D is None: sys.stderr.write(f"{p}: no tree, two copies share fewer than 100 aligned bases\n"); continue
        ch, root = nj(D); u = np.median((M < 4).sum(1)); print(os.path.basename(p).split("_f8192")[0], len(n), k, k - 1, *(transfers(ch, root, arm, t / u - 1e-9) for t in (2, 0, 6)), sep="\t", flush=True)
