#!/usr/bin/env python3
"""Lane D round 2: independent rebuild of the four-map certain-PHR ratio fit.

Reads the per-map tables in `certain/review/fin3/tab_genome/*.npz` (produced by
`contact_certain_ratio.py table`) and reimplements the Poisson model of
`scripts/hic/contact_certain_ratio.py` from those tables and the map metadata files
(domains, arms/Jaccard, covariates, cytobands, groups).

Model (as in contact_certain_ratio.py):
  For map m, a contact is a placed arm pair q and a true arm pair p, with true
  distance class k (0..20; unordered 5-kb edges 10,25,50,100,200 kb) and placed
  distance class k1.  Simulated contacts contribute a transfer matrix
        M_m[q,p] = sum_{sim contacts (q,p,k)} tw * G_m[k]
  where tw = bin_pairs of the true PHR pair (PHR_length/5000 product, optionally
  multiplied by the length/edit composition weight if REWEIGHT=1).  Expected
  real contacts on placed pair q are
        E[q] = sum_p M_m[q,p] * exp( X_m[p] @ b_map ) + F_m[q]
  with X_m[p] = [similarity-class columns (shared across maps), intercept,
  standardized covariates (same arm suffix, |log10 chrom-size ratio|, absolute
  differences of compartment/Alu/L1), arm indicators]; F_m is the expectation of
  contacts whose true pair was left out, obtained from a separate fit of all arms
  with class-by-group interactions.  G_m (21 true distance classes) are updated
  alternately to match the observed placed-distance-class marginals.  The fit is
  a ridge-penalized Poisson likelihood (ridge 1e-9 on shared class columns,
  1e-2 on map-specific columns), solved by Levenberg-Marquardt.

The script independently computes: base four-map ratios, nested UNIQUE filters
(UNIQUE=1,3), molecule weights (read/contact/reads), REWEIGHT, no-reassignment
sensitivity, and (optional) planted positive/neutral calibration via simulated
counts from the null fit.
"""
import collections, csv, gzip, math, os, re, sys, time
import numpy as np
import scipy.sparse as sp
import pandas as pd

ROOT = "/home/erikg/phrs"
MOO = "/moosefs/guarracino/HPRCv2/PHR_III"
TAB = f"{MOO}/simhic_final33/certain/review/fin3/tab_genome"
DATA = f"{MOO}/simhic_final33/certain/review/data"
COMFILE = f"{MOO}/simhic_final33/certain/review/ratio/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"
OUT = f"{ROOT}/reconciliation/lanes/D/tables"
MAPS = ("porec", "cifi", "hg002hic", "chm13")
COM = None
ARM = lambda e: re.sub("_MATERNAL|_PATERNAL", "", e)
HOMOLOGS = lambda a, b: {a[:4], b[:4]} == {"chrX", "chrY"} and a[-1] == b[-1]
EDGE = np.array([10, 25, 50, 100, 200]) * 1000
KL = {frozenset((k, l)): i for i, (k, l) in enumerate((k, l) for k in range(6) for l in range(k, 6))}
NK = len(KL)  # 21


def rd(path):
    if path.endswith(".gz"):
        return csv.DictReader(gzip.open(path, "rt"), delimiter="\t")
    return csv.DictReader(open(path), delimiter="\t")


def load_communities(path=COMFILE):
    out = {}
    for r in rd(path):
        k = list(r.values())[0].replace("_parm", "_p").replace("_qarm", "_q")
        out[k] = list(r.values())[1]
    return out


def cols(x, lev):
    return np.array([x == v for v in lev], float).T


class MapData:
    def __init__(self, name, unique=0, reweight=False, weight="read", drop_reassigned=False):
        z = np.load(f"{TAB}/{name}.npz", allow_pickle=True)
        self.name = name
        self.A = [str(a) for a in z["arms"]]
        nA = len(self.A)
        dom_f, ar_f, cov_f, cyt_f = [str(f) for f in z["files"]]
        J = {}
        for r in rd(ar_f):
            if r["arm_a"] != r["arm_b"]:
                J[frozenset((r["arm_a"], r["arm_b"]))] = float(r["mean_jaccard"])
        D = list(rd(dom_f))
        E = [(ARM(d["end"]), d["chrom"]) for d in D]
        P = set()
        for i, (a, c) in enumerate(E):
            for b, d in E[i + 1:]:
                if a != b and c != d and frozenset((a, b)) in J and not HOMOLOGS(a, b):
                    P.add(tuple(sorted((a, b))))
        self.pairs = sorted(P)
        self.n = len(self.pairs)
        self.ab = np.array([(self.A.index(a), self.A.index(b)) for a, b in self.pairs], int)
        look = np.full(nA * nA, -1)
        for i, (a, b) in enumerate(self.ab):
            look[a * nA + b] = i
        self.look = look
        self.J = np.array([J[frozenset(p)] for p in self.pairs])
        cut = np.quantile(self.J[self.J > 0], [.5, .75])
        self.cut = cut
        self.sim = np.digitize(self.J, cut, right=True)   # 0 lower, 1 third, 2 top
        global COM
        if COM is None:
            COM = load_communities()
        self.com = np.array([2 * (COM.get(a, a) == COM.get(b, b)) for a, b in self.pairs], float)
        self.kind = np.array(z["kind"])
        self.groups = [str(g) for g in z["groups"]]
        self.total = z["total"]
        # real contacts, filtered by nested uniqueness (column 6 = place(k))
        R = z["real"]
        T = z["true"]
        if unique:
            R = R[R[:, 6] >= unique]
            T = T[T[:, 6] >= unique]
        # real: columns paircode, placed class, extra edits, read id, #monomer pairs, #between pairs, place
        q = look[R[:, 0].astype(int)]
        k = q >= 0
        self.rq = q[k]
        self.rk = R[k, 1].astype(int)
        self.rx = R[k, 2]
        self.rid = R[k, 3].astype(int)
        if weight == "read":
            self.rw = 1.0 / R[k, 4]
        elif weight == "reads":
            self.rw = 1.0 / R[k, 5]
        elif weight == "contact":
            self.rw = np.ones(k.sum())
        else:
            raise ValueError(weight)
        self.weight = weight
        # true/simulated: pair code, placed class, extra edits, true pair code, true class, tw, place, reweight
        T = T.copy()
        if reweight:
            T[:, 5] = T[:, 5] * T[:, 7]
        q = np.where(T[:, 0] >= 0, look[T[:, 0].astype(int)], -1)
        p = look[T[:, 3].astype(int)]
        k = (q >= 0) & (p >= 0)
        if drop_reassigned:
            k &= (q == p)
        self.tq, self.tk1, self.tx, self.tp, self.tk, self.tw = (
            q[k], T[k, 1].astype(int), T[k, 2], p[k], T[k, 4].astype(int), T[k, 5])
        self.reweight = reweight
        self.unique = unique
        # covariates and fixed design (map-specific)
        sizes = {}
        for l in open(cyt_f):
            f = l.split("\t")
            sizes[f[0]] = max(sizes.get(f[0], 0), int(f[2]))
        V = {r[0]: np.array([float(x) for x in r[1:]]) for r in list(csv.reader(open(cov_f), delimiter="\t"))[1:]}
        g = np.array([[a[-1] == b[-1],
                       abs(np.log10(sizes[a[:-2]] / sizes[b[:-2]])),
                       *abs(V[a] - V[b])] for a, b in self.pairs], float)
        g = (g - g.mean(0)) / np.where(g.std(0) > 0, g.std(0), 1.0)
        Z = np.zeros((self.n, nA))
        Z[np.arange(self.n), self.ab[:, 0]] = 1
        Z[np.arange(self.n), self.ab[:, 1]] = 1
        self.fix = np.hstack([np.ones((self.n, 1)), g, Z])

    def left(self, mode):
        if mode == 0:
            return np.zeros(self.n, int)
        return np.isin(self.kind, range(1, mode + 1))[self.ab].sum(1)

    def observed(self, t, keep, w=None):
        """Real observed counts per placed pair and per placed distance class."""
        k = (self.rx >= t) & keep[self.rq]
        rw = self.rw * (1.0 if w is None else w[self.rq])
        y_pair = np.bincount(self.rq[k], rw[k], self.n)
        y_class = np.bincount(self.rk[k], rw[k], NK)
        return y_pair, y_class


def solve_penalised(D, b, r, ridge, maxit=300):
    """Levenberg-Marquardt for penalized Poisson likelihood, as in contact_certain_ratio.py."""
    b = b.copy()

    def value(b):
        s = -0.5 * float((ridge * b * b).sum())
        for M, X, y, w, ix, F in D:
            E = np.maximum(M @ np.exp(np.clip(X @ b[ix], -30, 30)) + F, 1e-300)
            s += float((w * (y * np.log(E) - E)).sum())
        return s

    def slope(b):
        H = np.diag(ridge).astype(float)
        g = -ridge * b
        for M, X, y, w, ix, F in D:
            lam = np.exp(np.clip(X @ b[ix], -30, 30))
            E = np.maximum(M @ lam + F, 1e-300)
            Q = M @ (lam[:, None] * X)
            g[ix] += Q.T @ (w * (y / E - 1.0))
            H[np.ix_(ix, ix)] += Q.T @ ((w / E)[:, None] * Q)
        return g, H

    mu = 0.0
    c = value(b)
    g, H = slope(b)
    for it in range(maxit):
        try:
            st = np.linalg.solve(H + mu * np.diag(np.diag(H)), g)
        except np.linalg.LinAlgError:
            st = np.linalg.pinv(H) @ g
        if mu < 1e-6 and float(g @ st) < 1e-10 * max(1.0, abs(c)):
            break
        if np.abs(st).max() < 20:
            v = value(b + st)
        else:
            v = -np.inf
        if v >= c - 1e-10 * abs(c):
            b = b + st
            c = v
            g, H = slope(b)
            mu = 0 if mu < 1e-6 else mu / 10.0
        else:
            mu = max(mu * 8, 1e-5)
        if mu >= 1e9:
            break
    return b




def run_fit(maps, Y, C, keep, t, W=None, V=None, S=None, start=None,
            dist=True, tol=2e-4, limit=300, free=None):
    """Core fit with observed Y=(per-pair counts, per-placed-class counts) per map."""
    nc = C[0].shape[1]
    free = nc if free is None else free
    o = np.cumsum([nc] + [m.fix.shape[1] for m in maps])
    ridge = np.full(o[-1], 1e-2)
    ridge[:free] = 1e-9
    G = [np.ones(NK) for _ in maps]
    b = np.zeros(o[-1])
    P = []
    for i, m in enumerate(maps):
        w = np.ones(m.n) if W is None else np.asarray(W[i], float)
        kp = keep[i] & (w > 0)
        sel = (m.tx >= t) & kp[m.tq]
        if S is not None:
            sel = sel & S[i]
        k = sel & kp[m.tp]
        u = sel & ~kp[m.tp]
        if u.any():
            assert V is not None, "contacts from true pairs left out need V"
            v = np.asarray(V[i])[u]
        else:
            v = np.zeros(0)
        tq, tk1, tp, tk, tw = m.tq[k], m.tk1[k], m.tp[k], m.tk[k], m.tw[k]
        cell, inv = np.unique(tq * m.n + tp, return_inverse=True)
        cq, cp = cell // m.n, cell % m.n
        F0 = np.bincount(m.tq[u], v, m.n)
        F1 = np.bincount(m.tk1[u], v * w[m.tq[u]], NK)
        X = np.hstack([C[i], m.fix])
        ix = np.r_[np.arange(nc), np.arange(o[i], o[i + 1])]
        P.append(dict(m=m, tq=tq, tk1=tk1, tp=tp, tk=tk, tw=tw, w=w, cq=cq, cp=cp,
                      inv=inv, X=X, ix=ix, F0=F0, F1=F1, kp=kp, n=m.n))
        b[o[i]] = np.log(max(np.asarray(Y[i][0])[kp].sum(), 1.0) / max(np.sum(tw), 1e-300))
    if start is not None:
        b = start[0].copy()
        G = [g.copy() for g in start[1]]
    last = None
    d = np.inf
    rounds = 0
    for rounds in range(limit if dist else 1):
        D = []
        for i, pd in enumerate(P):
            m = pd["m"]
            if len(pd["cq"]) == 0:
                D.append((sp.csr_matrix((m.n, m.n)), pd["X"], np.zeros(m.n), pd["w"],
                          pd["ix"], pd["F0"]))
                continue
            vals = pd["tw"] * G[i][pd["tk"]]
            M = sp.csr_matrix((np.bincount(pd["inv"], vals, len(pd["cq"])),
                               (pd["cq"], pd["cp"])), shape=(m.n, m.n))
            ok = pd["kp"] & (np.asarray(M.sum(1)).ravel() > 0)
            y = np.asarray(Y[i][0], float)
            D.append((M[ok], pd["X"], y[ok], pd["w"][ok], pd["ix"], pd["F0"][ok],
                      ok, pd))
        # pack D for solver (solver expects 6-tuples)
        Dsolve = [d6[:6] for d6 in D]
        b = solve_penalised(Dsolve, b, ridge, ridge)
        if last is not None and np.max(np.abs(b[:free] - last)) < tol:
            break
        d = np.inf if last is None else float(np.max(np.abs(b[:free] - last)))
        last = b[:free].copy()
        if dist:
            for i, d6 in enumerate(D):
                ok, pd = d6[6], d6[7]
                m = pd["m"]
                if len(pd["tq"]) == 0:
                    continue
                lam = pd["tw"] * G[i][pd["tk"]] * np.exp(np.clip(pd["X"][pd["tp"]] @ b[pd["ix"]], -30, 30)) * pd["w"][pd["tq"]]
                u_k = np.bincount(pd["tk"], lam, NK)
                pred_placed = np.bincount(pd["tk1"], lam, NK)
                ycl = np.asarray(Y[i][1], float)
                ratio = (ycl + .5) / (pred_placed + pd["F1"] + .5)
                num = np.bincount(pd["tk"], lam * ratio[pd["tk1"]], NK)
                f = (num + .5) / (u_k + .5)
                expo = 1.0 if rounds < 20 else (.5 if rounds < 80 else .2)
                G[i] = G[i] * f ** expo
                G[i] /= (G[i] * u_k).sum() / u_k.sum()
    info = dict(npairs=int(sum(int(d6[6].sum()) for d6 in D)) if dist else None)
    return b, G, rounds, d, info


def expected_all(maps, C, b, G):
    nc = C[0].shape[1]
    o = np.cumsum([nc] + [m.fix.shape[1] for m in maps])
    out = []
    for i, m in enumerate(maps):
        idx = np.r_[np.arange(nc), np.arange(o[i], o[i + 1])]
        X = np.hstack([C[i], m.fix])
        lam = np.exp(np.clip(X[m.tp] @ b[idx], -30, 30))
        out.append(m.tw * G[i][m.tk] * lam)
    return out


def setting(maps, t, mode, Y=None, S=None):
    keep = [m.left(mode) == 0 for m in maps]
    if mode:
        allkeep = [np.ones(m.n, bool) for m in maps]
        Y0 = Y if Y is not None else [m.observed(t, allkeep[i]) for i, m in enumerate(maps)]
        lv = [m.left(mode) for m in maps]
        Cf = [np.hstack([cols(m.sim, (2, 1)) * (l == g)[:, None] for g in (0, 1, 2)] +
                        [cols(l, (1, 2))]).astype(float) for m, l in zip(maps, lv)]
        b, G, _, _, _ = run_fit(maps, Y0, Cf, allkeep, t, S=S, free=2)
        V = expected_all(maps, Cf, b, G)
    else:
        V = None
        Y0 = Y if Y is not None else [m.observed(t, keep[i]) for i, m in enumerate(maps)]
    if Y is None:
        Yuse = [(y * k, m.observed(t, k)[1]) for m, k, (y, _) in zip(maps, keep, Y0)]
    else:
        Yuse = [(y * k, d) for m, k, (y, d) in zip(maps, keep, Y0)]
    return dict(keep=keep, V=V, Y=Yuse)


def ratio_fit(maps, t=3, mode=0, kind="sim", S=None, dist=True, W=None, start=None,
              grid_full=False, tol=2e-4, limit=300):
    st = setting(maps, t, mode, S=S)
    keep, V, Y = st["keep"], st["V"], st["Y"]
    if kind == "sim":
        C = [cols(m.sim, (2, 1)) for m in maps]
    elif kind == "com":
        C = [cols(m.com, (2,)) for m in maps]
    else:
        raise ValueError(kind)
    b, G, rounds, d, info = run_fit(maps, Y, C, keep, t, W=W, V=V, S=S, start=start,
                                    dist=dist, tol=tol, limit=limit)
    return dict(b=b, G=G, rounds=rounds, change=d, keep=keep, V=V, C=C, Y=Y, info=info)


def load_maps(names=MAPS, unique=0, reweight=False, weight="read", drop_reassigned=False):
    return [MapData(n, unique=unique, reweight=reweight, weight=weight,
                    drop_reassigned=drop_reassigned) for n in names]


if __name__ == "__main__" and len(sys.argv) == 1:
    # quick test: base all four maps mode 0 and mode 1/2
    for unique in (0,):
        maps = load_maps(MAPS, unique=unique)
        for mode in (0, 1, 2):
            t0 = time.time()
            r = ratio_fit(maps, 3, mode)
            print(f"UNIQUE={unique} mode={mode} sim_ratio={np.exp(r['b'][0]):.6f} "
                  f"third={np.exp(r['b'][1]):.6f} rounds={r['rounds']} change={r['change']:.2e} "
                  f"sec={time.time()-t0:.1f}", flush=True)


def null_fit(maps, t=3):
    """Null model with no similarity classes (one zero class column, as contact_certain_ratio.py)."""
    C0 = [np.zeros((m.n, 1)) for m in maps]
    ones = [np.ones(m.n, bool) for m in maps]
    Y = [m.observed(t, ones[i]) for i, m in enumerate(maps)]
    b, G, _, _, _ = run_fit(maps, Y, C0, ones, t, free=1)
    return b, G


def draw_known(maps, null, t, mode, R, SD, seed, N_eff=None, temp_maps=None):
    """One planted-ratio draw, following contact_certain_ratio.py _known (NOJACK=1).

    maps: MapData after the desired UNIQUE filter; null: (b, G) from null_fit.
    If temp_maps is None, uses maps with tw*Poisson(1) noise as the simulation weights.
    Returns (top ratio, third ratio, retained weight total).
    """
    b, G = null
    rng = np.random.default_rng(seed)
    o = np.cumsum([1] + [m.fix.shape[1] for m in maps])
    z = dict(zip(sorted({x for m in maps for x in m.A}), rng.normal(0, SD, 99)))
    if N_eff is None:
        N_eff = []
        for m in maps:
            w = np.bincount(m.rid[m.rx >= t], m.rw[m.rx >= t])
            N_eff.append(float(w.sum() ** 2 / max((w ** 2).sum(), 1e-300)))
    new = []
    Y = []
    drawn = []
    made = 0.0
    for i, m in enumerate(maps):
        npair = len(m.tq)
        _rand = rng.random(npair)
        c = np.ones(npair) * 1.0
        if temp_maps is not None:
            n_ = temp_maps[i]
        else:
            import copy as _copy
            n_ = _copy.copy(m)
            n_.tw = m.tw * c
        # Poisson resampling of the simulation weights (maps are not 'exact')
        c = rng.poisson(1, npair) * 1.0
        n_.tw = m.tw * c
        new.append(n_)
        pair_z = np.array([z[x] + z[y] for x, y in m.pairs])
        cls = ((m.sim == 2) + .5 * (m.sim == 1))[m.tp]
        lam = m.tw * G[i][m.tk] * np.exp(np.clip(m.fix[m.tp] @ b[o[i]:o[i + 1]] +
                                                (np.log(R) + pair_z)[m.tp] * cls, -30, 30))
        k = m.tx >= t
        f = N_eff[i] / max(lam[k].sum(), 1e-300)
        n = rng.poisson(lam * f * k)
        made += float(lam.sum() * f)
        drawn.append(n)
        Y.append((np.bincount(m.tq, n, m.n),
                  np.bincount(m.tk1, n * (m.left(mode) == 0)[m.tq], NK)))
    st = setting(new, t, mode, Y=Y)
    C = [cols(m.sim, (2, 1)) for m in maps]
    b2, G2, rounds, d, _info = run_fit(new, st["Y"], C, st["keep"], t, V=st["V"])
    return float(np.exp(b2[0])), float(np.exp(b2[1])), float(sum(n.sum() for n in drawn))


def run_main_tables():
    """Run the base, nested-uniqueness, weight, reweight and no-reassignment configurations."""
    rows = []
    configs = []
    for unique in (0, 1, 3):
        configs.append(dict(unique=unique, weight="read", reweight=False, drop_reassigned=False, kinds=("sim", "com")))
        configs.append(dict(unique=unique, weight="contact", reweight=False, drop_reassigned=False, kinds=("sim",)))
        configs.append(dict(unique=unique, weight="reads", reweight=False, drop_reassigned=False, kinds=("sim",)))
    configs.append(dict(unique=0, weight="read", reweight=True, drop_reassigned=False, kinds=("sim",)))
    configs.append(dict(unique=0, weight="read", reweight=False, drop_reassigned=True, kinds=("sim",)))
    for cfg in configs:
        maps = load_maps(MAPS, unique=cfg["unique"], reweight=cfg["reweight"],
                         weight=cfg["weight"], drop_reassigned=cfg["drop_reassigned"])
        for kind in cfg["kinds"]:
            for mode in (0, 1, 2):
                t0 = time.time()
                r = ratio_fit(maps, 3, mode, kind=kind)
                rec = dict(unique=cfg["unique"], weight=cfg["weight"], reweight=int(cfg["reweight"]),
                           drop_reassigned=int(cfg["drop_reassigned"]), kind=kind, mode=mode,
                           sim_ratio=float(np.exp(r["b"][0])),
                           third_ratio=float(np.exp(r["b"][1])) if kind == "sim" else np.nan,
                           rounds=r["rounds"], change=r["change"], npairs=r["info"].get("npairs"),
                           sec=round(time.time() - t0, 2))
                rows.append(rec)
                print(rec, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(f"{OUT}/r2_four_map_ratios.tsv", sep="\t", index=False)
    return df


def retention_table():
    """Contacts, reads, simulated contact weights and reassignment fractions by nested filter/mode."""
    allrows = []
    for unique in (0, 1, 3):
        maps = load_maps(MAPS, unique=unique, weight="read")
        for mode in (0, 1, 2):
            for m in maps:
                keep = m.left(mode) == 0
                kr = (m.rx >= 3) & keep[m.rq]
                ks = (m.tx >= 3) & keep[m.tq] & keep[m.tp]
                # per-real weight sums
                rw = m.rw[kr]
                rec = dict(unique=unique, mode=mode, map=m.name,
                           pairs_total=m.n, pairs_kept=int(keep.sum()),
                           real_contacts=int(kr.sum()), real_reads=int(len(set(m.rid[kr].tolist()))),
                           real_read_weight=float(rw.sum()),
                           pairs_with_real=int(len(set(m.rq[kr].tolist()))),
                           sim_contacts=int(ks.sum()), sim_tw=float(m.tw[ks].sum()),
                           sim_tq_used=int(len(set(m.tq[ks].tolist()))),
                           sim_reassigned_contacts=int((m.tq[ks] != m.tp[ks]).sum()),
                           sim_reassigned_tw=float(m.tw[ks][m.tq[ks] != m.tp[ks]].sum()),
                           sim_reassigned_frac=float((m.tq[ks] != m.tp[ks]).mean()) if ks.any() else np.nan,
                           sim_reassigned_tw_frac=float(m.tw[ks][m.tq[ks] != m.tp[ks]].sum() / max(m.tw[ks].sum(), 1e-300)) if ks.any() else np.nan)
                # placed-pair similarity class weighted counts of real contacts
                cls = m.sim[m.rq[kr]]
                for lab, mask in (("low", cls == 0), ("third", cls == 1), ("top", cls == 2)):
                    rec[f"real_weight_{lab}"] = float(rw[mask].sum())
                rec["real_crude_top_low"] = float(rec["real_weight_top"] / max(rec["real_weight_low"], 1e-300))
                allrows.append(rec)
    df = pd.DataFrame(allrows)
    # aggregate over maps too
    agg = df.groupby(["unique", "mode"]).agg(
        pairs_total=("pairs_total", "sum"), pairs_kept=("pairs_kept", "sum"),
        real_contacts=("real_contacts", "sum"), real_reads=("real_reads", "sum"),
        real_read_weight=("real_read_weight", "sum"), sim_contacts=("sim_contacts", "sum"),
        sim_tw=("sim_tw", "sum"), sim_tq_used=("sim_tq_used", "sum"),
        sim_reassigned_contacts=("sim_reassigned_contacts", "sum"),
        sim_reassigned_tw=("sim_reassigned_tw", "sum"),
        real_weight_low=("real_weight_low", "sum"), real_weight_third=("real_weight_third", "sum"),
        real_weight_top=("real_weight_top", "sum")).reset_index()
    agg["map"] = "ALL"
    agg["sim_reassigned_frac"] = agg.sim_reassigned_contacts / agg.sim_contacts.clip(lower=1)
    agg["sim_reassigned_tw_frac"] = agg.sim_reassigned_tw / agg.sim_tw.clip(lower=1e-300)
    agg["real_crude_top_low"] = agg.real_weight_top / agg.real_weight_low.clip(lower=1e-300)
    df = pd.concat([df, agg], ignore_index=True)
    df.to_csv(f"{OUT}/r2_four_map_retention.tsv", sep="\t", index=False)
    return df


def validation_against_stored():
    """Compare recomputed ratios with data/audit_sources/contact3d/ratio/{main,more}.tsv."""
    stored = {}
    for fn in ("main.tsv", "more.tsv"):
        p = f"{ROOT}/data/audit_sources/contact3d/ratio/{fn}"
        if not os.path.exists(p):
            continue
        for r in csv.reader(open(p), delimiter="\t"):
            maps, t, mode, weight, opt, q, val = r
            if maps != "+".join(MAPS) or t != "3":
                continue
            if q not in ("sim_ratio", "third_ratio", "com_ratio"):
                continue
            stored[(mode, weight, opt, q)] = float(val)
    df = pd.read_csv(f"{OUT}/r2_four_map_ratios.tsv", sep="\t")
    rows = []
    for _, r in df.iterrows():
        if r.weight not in ("read", "contact") or r.drop_reassigned:
            continue
        if r.reweight:
            opt = "REWEIGHT=1"
        elif int(r["unique"]) == 0:
            opt = "-"
        else:
            opt = f"UNIQUE={int(r['unique'])}"
        for q in ("sim_ratio", "third_ratio", "com_ratio"):
            if q in ("sim_ratio", "third_ratio") and r.kind != "sim":
                continue
            if q == "com_ratio" and r.kind != "com":
                continue
            if q == "third_ratio" and (isinstance(r.third_ratio, float) and np.isnan(r.third_ratio)):
                continue
            key = (str(int(r["mode"])), r.weight, opt, q)
            if key not in stored:
                continue
            val = float(r.sim_ratio) if q in ("sim_ratio", "com_ratio") else float(r.third_ratio)
            rows.append(dict(unique=int(r["unique"]), weight=r.weight, reweight=int(r.reweight),
                             kind=r.kind, mode=int(r["mode"]), quantity=q,
                             stored=stored[key], recomputed=val, diff=val - stored[key]))
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT}/r2_four_map_validation.tsv", sep="\t", index=False)
    return out


if __name__ == "__main__" and len(sys.argv) > 1:
    import pandas as pd
    cmd = sys.argv[1]
    if cmd == "main":
        run_main_tables()
    elif cmd == "retention":
        retention_table()
    elif cmd == "validate":
        print(validation_against_stored().to_string(index=False))
    elif cmd == "marginal":
        marginal_vs_conditional()


def marginal_vs_conditional():
    """Same four-map fit with no covariates/arms (marginal), covariates only, arms only, full."""
    import copy
    rows = []
    for unique in (0, 1, 3):
        maps = load_maps(MAPS, unique=unique, weight="read")
        for mode in (0, 1, 2):
            for variant in ("marginal_intercept_only", "covariates_only", "arms_only", "full"):
                mm = []
                for m in maps:
                    c = copy.copy(m)
                    if variant == "marginal_intercept_only":
                        c.fix = c.fix[:, :1]
                    elif variant == "covariates_only":
                        c.fix = c.fix[:, :6]   # intercept + 5 covariates (no arm indicators)
                    elif variant == "arms_only":
                        c.fix = np.hstack([c.fix[:, :1], c.fix[:, 6:]])
                    mm.append(c)
                r = ratio_fit(mm, 3, mode, kind="sim")
                rows.append(dict(unique=unique, mode=mode, variant=variant,
                                 top_coef=float(np.exp(r["b"][0])),
                                 third_coef=float(np.exp(r["b"][1])),
                                 rounds=r["rounds"], change=r["change"]))
                print("marg", unique, mode, variant, round(rows[-1]["top_coef"], 4), flush=True)
    pd.DataFrame(rows).to_csv(f"{OUT}/r2_four_map_marginal.tsv", sep="\t", index=False)
    return pd.DataFrame(rows)
