"""How often does the permutation of the arms give p <= 0.05, and how often does the jackknife interval leave 1 out, on maps drawn with a known ratio when the arms differ in their link (SD of the log ratio per arm)?
Draws as contact_certain_ratio.py known, permutations and jackknife as its command ratio. usage: contact_permutation_check.py TABLES COMMUNITIES EXTRA LEFT_OUT DRAWS PERMUTATIONS RATIO[,..] SD[,..]"""
import copy, os, sys, time, numpy as np, contact_certain_ratio as C
from multiprocessing import Pool
out, comf, t, mode, ND, NP = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:7]); com = {list(r.values())[0].replace("_parm", "_p").replace("_qarm", "_q"): list(r.values())[1] for r in C.rd(comf)}; maps = [C.Map(f"{out}/{n}.npz", com) for n in open(f"{out}/maps.txt").read().split()]
N = [(lambda w: w.sum() ** 2 / (w ** 2).sum())(np.bincount(m.rid[m.rx >= t], m.rw[m.rx >= t])) for m in maps]; null = C.fit(maps, [m.data(t, np.ones(m.n, bool)) for m in maps], [np.zeros((m.n, 1)) for m in maps], [np.ones(m.n, bool) for m in maps], t)
def one(a):
    seed, R, SD = a; rng = np.random.default_rng(seed); Y = []; drawn = []; new = []; b, G = null; o = np.cumsum([1] + [m.fix.shape[1] for m in maps]); z = dict(zip(sorted({x for m in maps for x in m.A}), rng.normal(0, SD, 99)))
    for i, m in enumerate(maps):
        c = np.ones(len(m.tq)) if m.exact else rng.poisson(1, len(m.tq)) * 1.0; n_ = copy.copy(m); n_.tw = m.tw * c; new.append(n_)
        lam = m.tw * G[i][m.tk] * np.exp(m.fix[m.tp] @ b[o[i]:o[i + 1]] + (np.log(R) + np.array([z[x] + z[y] for x, y in m.pairs])[m.tp]) * ((m.sim == 2) + .5 * (m.sim == 1))[m.tp]); k = m.tx >= t; n = rng.poisson(lam * N[i] / lam[k].sum() * k); drawn.append(n); Y.append((np.bincount(m.tq, n, m.n), np.bincount(m.tk1, n * (m.left(mode) == 0)[m.tq], C.NK)))
    s = C.Setting(new, t, mode, Y=Y); K = [C.cols(m.sim, (2, 1)) for m in maps]; sim = [m.sim for m in maps]; b, G = s.fit(sim, (2, 1)); b0, G0 = s.fit([np.zeros(m.n) for m in maps], (2, 1)); obs = s.fit(sim, (2, 1), dist=False, start=(b0, G0))[0][0]; V = s.values(K, b, G); P = []
    for _ in range(NP):
        P.append(s.fit(C.permuted(maps, "sim", rng), (2, 1), dist=False, start=(b0, G0))[0][0])
    v = []
    for x in sorted({m.A[j] for m, k in zip(maps, s.keep) for j in np.unique(m.ab[k])}):
        W = [np.array([x not in p for p in m.pairs], float) for m in maps]; Z = [(y, np.bincount(m.tk1, n * (k & (w > 0))[m.tq], C.NK)) for m, n, w, k, (y, _) in zip(maps, drawn, W, s.keep, Y)]; v.append(C.fit(new, Z, K, s.keep, t, W=W, V=V, start=(b, G), tol=2e-3, limit=60, strict=False)[0][0])
    se, lo, hi = C.interval(np.array(v), b[0]); return b[0], se, lo, hi, (1 + (abs(np.array(P)) >= abs(obs) - 1e-12).sum()) / (NP + 1)
if __name__ == "__main__":
    print("#", *sys.argv, [m.name for m in maps], "effective reads", [round(x) for x in N], flush=True)
    with Pool(C.CPUS) as p:
        for R in map(float, sys.argv[7].split(",")):
            for SD in map(float, sys.argv[8].split(",")): t0 = time.time(); v = np.array(p.map(one, [(i, R, SD) for i in range(ND)], chunksize=1)); print(f"ratio {R:g}, SD of the arms {SD:g}: median {np.exp(np.median(v[:, 0])):.2f}, standard error of the log (jackknife, median) {np.median(v[:, 1]):.3f}, real spread {v[:, 0].std():.3f} | permutation p <= 0.05 in {np.mean(v[:, 4] <= .05):.3f}, <= 0.01 in {np.mean(v[:, 4] <= .01):.3f} | interval without 1 in {np.mean((v[:, 2] > 1) | (v[:, 3] < 1)):.3f}, above 1 in {np.mean(v[:, 2] > 1):.3f}, holds the truth in {np.mean((v[:, 2] <= R) & (v[:, 3] >= R)):.3f} of {ND} draws, {NP} permutations [{time.time() - t0:.0f} s]", flush=True)
