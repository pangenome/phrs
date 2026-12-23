#!/usr/bin/env python3
"""Fig. 2a: do the communities occupy distinct regions of the layout? For every node of the main component, the share of its ten nearest nodes
(midpoint of the two node ends in the 2D layout) that carry the same community, against the share expected from the community sizes.
usage: layout_neighbours.py LAYOUT.tsv.gz NODE_COMMUNITY.tsv.gz OUT.tsv   (node = idx // 2 + 1, as in make_fig2a_pggb_layout.R)"""
import gzip, sys, numpy as np
from scipy.spatial import cKDTree
K = 10; lay, nc, out = sys.argv[1:4]
z = np.loadtxt(gzip.open(lay, "rt"), skiprows=1); z = z[np.argsort(z[:, 0])]
if not (z[:, 0] == np.arange(len(z))).all(): raise SystemExit("the idx column is not 0..n-1")
com = dict(l.split() for l in gzip.open(nc, "rt")); comp = z[0::2, 3].astype(int); main = np.where(comp == np.bincount(comp).argmax())[0]
C = np.array([com[str(i + 1)] for i in main]); XY = ((z[0::2, 1:3] + z[1::2, 1:3]) / 2)[main]; U, ci = np.unique(C, return_inverse=True); n = np.bincount(ci)
_, j = cKDTree(XY).query(XY, k=K + 1, workers=8); j = np.where(j[:, :1] == np.arange(len(j))[:, None], j, np.c_[np.arange(len(j)), j[:, :K]])[:, 1:]  # the node itself is not its own neighbour
h = (ci[j] == ci[:, None]).mean(1)
with open(out, "w") as o:
    o.write("community\tnodes\tneighbours\tsame_community\texpected_from_sizes\n")
    for i in sorted(range(len(U)), key=lambda i: int(U[i][1:])): o.write(f"{U[i]}\t{n[i]}\t{K}\t{h[ci == i].mean():.4f}\t{n[i] / len(C):.4f}\n")
    o.write(f"all\t{len(C)}\t{K}\t{h.mean():.4f}\t{((n / len(C)) ** 2).sum():.4f}\n")
print(open(out).read(), file=sys.stderr)
