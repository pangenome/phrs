"""Exact Mantel p when only a few arm pairs have similarity > 0: enumerate every placement of the nonzero similarity
values over the arm pairs (the zero-similarity pairs are exchangeable), same statistic as mantel_satmask.py."""
import sys, itertools, csv, numpy as np
from scipy.stats import rankdata
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from mantel_satmask import read_dist, read_contact, pair_type
dist_f, cdir, pairs = sys.argv[1], sys.argv[2], sys.argv[3]
arms, dist = read_dist(dist_f)
for st in ["leptotene", "zygotene", "pachytene", "diplotene"]:
    for res in (20000, 50000):
        con = read_contact(f"{cdir}/mouse_{st}_phr_{res}bp_seqlevel.tsv")
        keys = [k for k in con if k in dist and k[0] != k[1] and (pairs == "all" or pair_type(k) == pairs)]
        x = np.array([1.0 - dist[k] for k in keys]); ry = rankdata([con[k] for k in keys]); n = len(x)
        nz = sorted(x[x > 0]); m = len(nz)
        if m == 0 or len(set(ry)) < 2: print(st, res, n, m, "undefined"); continue
        obs = np.corrcoef(rankdata(x), ry)[0, 1]; ge = tot = 0
        for pos in itertools.permutations(range(n), m):
            z = np.zeros(n); z[list(pos)] = nz
            r = np.corrcoef(rankdata(z), ry)[0, 1]; tot += 1; ge += r >= obs - 1e-12
        print(f"{st} {res // 1000}kb n={n} similarity>0={m} rho={obs:+.4f} exact p={ge / tot:.5f} ({ge}/{tot})")
