#!/usr/bin/env python3
"""Does the model of contact_certain_ratio.py find the share of true contacts when the extra true contacts lie between nearly identical ends, where the rule (3 or more extra edits) recognizes almost none? We draw maps as in 'contact_certain_ratio.py known' (one density, arm effects
and distances of the real map, number of recognized reads of the real map), with the density of the pairs of arms whose recognized share is below LIMIT multiplied by K, and compare the planted share of true contacts with the share that the model gives (median of DRAWS maps).
usage: contact_model_blind.py OUT_TSV DRAWS LIMIT[,..] K[,..] MAP.npz [..]"""
import copy, sys, time, numpy as np, contact_certain_ratio as c
from multiprocessing import Pool
N, LIM, KS = int(sys.argv[2]), [float(x) for x in sys.argv[3].split(",")], [float(x) for x in sys.argv[4].split(",")]; t = 3
com = {}; maps = [c.Map(n, com) for n in sys.argv[5:]]
def one(a):
    i, lim, K, seed = a; m = maps[i]; rng = np.random.default_rng(seed); b, G, n0 = NULL[i]; k = m.tx >= t; rec = np.bincount(m.tp, m.tw * k, m.n) / np.maximum(np.bincount(m.tp, m.tw, m.n), 1e-300); B = rec < lim
    lam = m.tw * G[0][m.tk] * np.exp(m.fix[m.tp] @ b[1:]) * np.where(B, K, 1)[m.tp]; f = n0 / lam[k].sum(); n = rng.poisson(lam * f * k); q = copy.copy(m); q.tw = m.tw * (1 if m.exact else rng.poisson(1, len(m.tq))); Y = [(np.bincount(m.tq, n, m.n), np.bincount(m.tk1, n, c.NK))]
    s = c.Setting([q], t, 0, Y=Y); C = [c.cols(m.sim, (2, 1))]; 
    try: b1, G1, ok = s.fit([m.sim], (2, 1), strict=False)
    except AssertionError: return 0, B.sum(), lam.sum() * f / T[i], np.nan  # no solution
    return ok, B.sum(), lam.sum() * f / T[i], sum(e.sum() for e in c.expected([q], C, b1, G1)) / T[i]
if __name__ == "__main__":
    NULL = []; T = []; log = lambda *a: print(time.strftime('[%H:%M:%S]'), *a, flush=True)
    for m in maps:
        k = m.rx >= t; w = np.bincount(m.rid[k], m.rw[k]); n0 = w.sum() ** 2 / (w ** 2).sum(); b, G = c.fit([m], [m.data(t, np.ones(m.n, bool))], [np.zeros((m.n, 1))], [np.ones(m.n, bool)], t); NULL.append((b, G, n0)); T.append(m.total * n0 / m.rw[k].sum())
        r = np.bincount(m.tp, m.tw * (m.tx >= t), m.n) / np.maximum(np.bincount(m.tp, m.tw, m.n), 1e-300); log(m.name, "pairs of arms", m.n, *(f"recognized below {l:g}: {(r < l).sum()}" for l in LIM))
    with Pool(c.CPUS) as p:
        J = [(i, l, K, s) for i in range(len(maps)) for l in LIM for K in KS for s in range(N)]; V = p.map(one, J, chunksize=1)
        with open(sys.argv[1], "w") as f:
            print("map", "recognized_below", "pairs_of_arms", "density_times", "planted_pct", "model_pct", "model_low", "model_high", "draws", "distance_classes_settled", "no_solution", sep="\t", file=f)
            for i, m in enumerate(maps):
                for l in LIM:
                    for K in KS: v = np.array([x for x, j in zip(V, J) if j[:3] == (i, l, K)]); print(m.name, f"{l:g}", int(v[0, 1]), f"{K:g}", *(f"{100 * x:.4g}" for x in (np.median(v[:, 2]), np.nanmedian(v[:, 3]), *np.nanpercentile(v[:, 3], (2.5, 97.5)))), len(v), int(v[:, 0].sum()), int(np.isnan(v[:, 3]).sum()), sep="\t", file=f)
    log("done")
