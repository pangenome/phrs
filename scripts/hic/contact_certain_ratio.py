"""Are the certain contacts between PHRs of different chromosomes denser between arms with similar PHRs? Four contact maps, each and together.
A contact is certain when no chromosome of the genome holds both monomers with fewer than EXTRA extra edits (contact_genome_check.py) and both have at most 10 own edits. Similar ends hide true contacts and move them to other ends, so the
expected number of a placed pair of arms comes from simulated true contacts (the same number for every pair of PHRs, mapped and checked like the real reads):
  expected(placed pair) = sum over the simulated contacts that are certain and placed on that pair of [bin pairs of 5 kb of their true pair of PHRs x density of their true pair of arms x density of the class of their two distances from the telomere]
  density of a true pair of arms = exp(effect of each arm + differences of the two arms in the covariates of the paper + class of PHR similarity: lower, third quarter, most similar quarter of the pairs with shared sequence)
Poisson likelihood, each map with its own arm effects, covariates and 21 distance classes, class effects common to the maps. A read with n monomers in PHRs has n(n-1)/2 pairs of monomers and each counts 2/(n(n-1)), so every read weighs as one pair.
Xp-Yp and Xq-Yq are no pairs of arms: X and Y are homologs at their pseudo-autosomal ends, like the two copies of an autosome. Without acrocentric short arms (and X, Y): only placed pairs of the other arms, the contacts expected from true pairs with an arm that is left out come from the fit of all the arms (output: their share).
  contact_certain_ratio.py table MAPS_TSV OUTDIR                      certain contacts of every map (3 or more extra edits, every molecule once, without pairs whose mates overlap: contact_copies.py) and simulated contacts. The number of all the contacts of the map is stored times the share of the certain ones that is left without copies, for the share of true contacts. One row per map in MAPS_TSV: name, domains, arms table, covariates, cytobands (chromosome sizes), read tables (file with a comma list), check, true read tables, true checks, truth tables (or -), check of reads simulated without contacts between chromosomes, groups of arms (NAME=REGEX;NAME=REGEX, permutations stay inside a group and are the same for all the maps and LEFT_OUT leaves the first groups out)
  contact_certain_ratio.py ratio OUTDIR COMMUNITIES EXTRA LEFT_OUT PERMUTATIONS BOOTSTRAPS [WEIGHT]     LEFT_OUT: 0 none, 1 the first group (acrocentric short arms), 2 the first two (also X and Y). WEIGHT: read (default), contact, reads (1/contacts of the read between arms).
    Environment: RESULT=FILE gets one row per number, UNIQUE=N keeps the contacts whose two monomers have at least N extra edits on every other arm and chromosome, REWEIGHT=1 gives the simulated monomers the lengths and own edits of the real ones, CUTS=.5,.75 the quantiles of the similarity (pairs with shared sequence, of all the arms) that end the lower class and start the most similar one, CUTKEPT=1 the same quantiles without the pairs that LEFT_OUT leaves out
  contact_certain_ratio.py known OUTDIR COMMUNITIES EXTRA LEFT_OUT DRAWS RATIO[,..] [SD[,..]]    maps made from the simulated contacts with a given ratio and the number of reads of the real maps, corrected with a resample of the simulated contacts (tables of neighbour_contacts.py arms hold one row per pair of arms and no simulation: no resample, no noise and no share of true contacts)
  contact_certain_ratio.py leave OUTDIR COMMUNITIES EXTRA LEFT_OUT                     without one arm, chromosome, community or map; two acrocentric short arms against what their contacts with other arms predict"""
import collections, copy, csv, gzip, os, random, re, sys, time, numpy as np, scipy.sparse as sp
from scipy.stats import t as student
from multiprocessing import Pool
from contact_copies import copies
rd = lambda p: csv.DictReader(gzip.open(p, "rt") if p.endswith(".gz") else open(p), delimiter="\t"); arm = lambda e: re.sub("_MATERNAL|_PATERNAL", "", e); homologs = lambda a, b: {a[:4], b[:4]} == {"chrX", "chrY"} and a[-1] == b[-1]; CPUS = int(os.environ.get("SLURM_CPUS_PER_TASK", os.environ.get("CPUS", 1)))
EDGE = np.array([10, 25, 50, 100, 200]) * 1000; KL = {frozenset((k, l)): i for i, (k, l) in enumerate((k, l) for k in range(6) for l in range(k, 6))}; NK = len(KL); NOJACK = int(os.environ.get("NOJACK", 0)); RESULT = os.environ.get("RESULT", os.devnull); OPT = " ".join(f"{k}={os.environ[k]}" for k in ("UNIQUE", "REWEIGHT", "CUTS", "CUTKEPT") if os.environ.get(k)); log = lambda *a: print(time.strftime("[%H:%M:%S]"), *a, flush=True)
def put(maps, t, mode, weight, **kv):  # RESULT: one row per number (maps, extra edits, groups of arms left out, weight, options, quantity, value)
    with open(RESULT, "a") as f: f.writelines("\t".join(map(str, ("+".join(m.name for m in maps), t, mode, weight, OPT or "-", k, v))) + "\n" for k, v in kv.items())
def monomers(path):  # contacts of a read table in the order of the check, with the number of monomers of the read in PHRs
    R = collections.defaultdict(list)
    for x in rd(path):
        if x["region"] == "PHR": R[x["read"]].append((x["end"], x["chrom"], (int(x["start"]) + int(x["stop"])) // 2))
    return [(r, len(v), x[0], x[2], y[0], y[2], i, j) for r, v in R.items() for i, x in enumerate(v) for j, y in enumerate(v[i + 1:], i + 1) if x[1] != y[1]]
LEN = np.array([100, 150, 200, 300, 500, 1000]); ERR = np.array([1, 3, 6, 11]); mono = lambda k, x: (int(np.searchsorted(LEN, int(k["length_" + x]), "right")), int(np.searchsorted(ERR, int(k["edits_" + x]), "right")))  # classes of length and own edits of a monomer
place = lambda k: 9 if "other_a" not in k else 0 if "NA" in (k["other_a"], k["other_b"]) else min(int(k["other_a"]), int(k["other_b"]))  # extra edits of the monomer that fits another arm or chromosome best
def composition(rows):  # share of the monomers of the contacts placed between two arms in every class
    h = np.zeros((len(LEN) + 1, len(ERR) + 1))
    for k in rows:
        if arm(k["end_a"]) != arm(k["end_b"]):
            for x in "ab": h[mono(k, x)] += 1
    return h / h.sum()
def table(r, out):
    DD = {d["end"]: d for d in rd(r["domains"])}; dist = lambda e, p: max(0, p - int(DD[e]["phr_start"]) if e.endswith("_p") else int(DD[e]["phr_end"]) - p); cls = lambda a, p, b, q: KL[frozenset((int(np.searchsorted(EDGE, dist(a, p), "right")), int(np.searchsorted(EDGE, dist(b, q), "right"))))]
    A = sorted({arm(e) for e in DD}); ix = {a: i for i, a in enumerate(A)}; n = len(A); code = lambda a, b: (lambda i, j: min(i, j) * n + max(i, j))(ix[arm(a)], ix[arm(b)]); size = {e: (int(d["phr_end"]) - int(d["phr_start"])) / 5000 for e, d in DD.items()}; W = collections.defaultdict(list)
    for e, d in DD.items(): W[d["chrom"]].append((int(d["phr_start"]), int(d["phr_end"]), e))
    end = lambda c, p, tol: next((e for s, t, e in W[c] if s - tol <= p <= t + tol), None); files = open(r["reads"]).read().replace(",", "\n").split(); tf, tc, tt = (r[k].split(",") for k in ("true_reads", "true_checks", "truth"))
    with Pool(min(CPUS, len(files) + len(tf))) as p: PP = p.map(monomers, files + tf, chunksize=1)
    def rows(tabs, check):
        P = [(f, *x) for f, g in enumerate(tabs) for x in g]; K = [k for c in check for k in rd(c)]
        if len(P) != len(K): P = [P[i] for i in sorted(random.Random(1).sample(range(len(P)), len(K)))]  # the random subset of contact_genome_check.py
        assert all(p[3] == k["end_a"] and p[5] == k["end_b"] for p, k in zip(P, K)), f"{r['name']} {check}: reads and check do not match"; return P, K
    P, K = rows(PP[:len(files)], r["check"].split(",")); between = collections.Counter(p[:2] for p in P if arm(p[3]) != arm(p[5])); R = []; T = []; rid = {}; none = 0; per = collections.Counter()
    C = [(p, k) for p, k in zip(P, K) if arm(p[3]) != arm(p[5]) and max(int(k["edits_a"]), int(k["edits_b"])) <= 10 and int(k["extra_edits"]) >= 3]; use = collections.defaultdict(list); [use[p[:2]].append(p[7:]) for p, k in C]; twice, piece = copies(files, use); cert = len(C); C = [(p, k) for p, k in C if p[:2] not in piece]; old = np.array([len(C), sum(2 / (p[2] * (p[2] - 1)) for p, k in C)]); C = [(p, k) for p, k in C if p[:2] not in twice]
    for (f, read, m, a, p, b, q, i, j), k in C: R.append((code(a, b), cls(a, p, b, q), int(k["extra_edits"]), rid.setdefault((f, read), len(rid)), m * (m - 1) / 2, between[f, read], place(k)))
    once = np.array([len(R), sum(1 / x[4] for x in R)]) / old
    real, null = composition(K), composition(rd(r["null_check"])); w_ = np.where((null > 0) & (real > 0), real / np.maximum(null, 1e-12), 1).clip(.1, 10); allc = len([1 for p in P if arm(p[3]) != arm(p[5])]); allw = sum(2 / (p[2] * (p[2] - 1)) for p in P if arm(p[3]) != arm(p[5])); head = f"contacts between PHRs {len(P)}, between arms {allc}, in reads that count as one {allw:.1f}, certain (3 extra edits) {cert}, of these with overlapping mates {cert - int(old[0])}, copies of a molecule {int(old[0]) - len(R)} (left: contacts {once[0]:.4f}, reads {once[1]:.4f})"
    for g, c, t in zip(PP[len(files):], tc, tt * len(tc) if tt == ["-"] else tt):
        P, K = rows([g], [c]); pairs_of = {}
        if t != "-":
            for i, x in enumerate(rd(t), 1):
                x = [z.split(":") for z in x["monomers"].split(",")]
                if len(x) == 2 and x[0][0] != x[1][0]: pairs_of[f"r{i}"] = [(end(c_, sum(map(int, s.split("-"))) // 2, 2000), sum(map(int, s.split("-"))) // 2) for c_, s, _ in x]
        for (_, read, m, a, p, b, q, *_), k in zip(P, K):
            v = k["read"].split(":"); tr = pairs_of.get(k["read"]) if t != "-" else [(end(v[1], int(v[2]), 300), int(v[2])), (end(v[4], int(v[5]), 300), int(v[5]))] if v[1] != v[4] else None
            if not tr or tr[0][0] is None or tr[1][0] is None or arm(tr[0][0]) == arm(tr[1][0]): none += 1; continue
            (u, up), (w, wp) = tr; same = arm(a) == arm(b); per[frozenset((u, w))] += 1; T.append((-1 if same else code(a, b), 0 if same else cls(a, p, b, q), int(k["extra_edits"]) if max(int(k["edits_a"]), int(k["edits_b"])) <= 10 else -1, code(u, w), cls(u, up, w, wp), size[u] * size[w], place(k), w_[mono(k, "a")] * w_[mono(k, "b")]))
    np.savez_compressed(f"{out}/{r['name']}.npz", arms=np.array(A), real=np.array(R, float), true=np.array(T, float), files=np.array([r["domains"], r["arms"], r["covariates"], r["cytobands"]]), total=np.array([allc, allw]) * once, groups=np.array([g.split("=")[0] for g in r["groups"].split(";")]), kind=np.array([next((i for i, g in enumerate(r["groups"].split(";"), 1) if re.search(g.split("=")[1], a)), 0) for a in A])); open(f"{out}/maps.txt", "a").write(r["name"] + "\n"); v = np.array(list(per.values()))
    log(r["name"], f"{head}, used (3, 9 extra edits) {sum(x[2] >= 3 for x in R)}, {sum(x[2] >= 9 for x in R)} in {len({x[3] for x in R if x[2] >= 3})}, {len({x[3] for x in R if x[2] >= 9})} reads; simulated {len(T)}, left out {none}, per pair of PHRs mean {v.mean():.1f}, 1st to 99th percentile {np.percentile(v, 1):.0f}-{np.percentile(v, 99):.0f}, certain {np.mean([x[2] >= 3 for x in T]):.3f}, {np.mean([x[2] >= 9 for x in T]):.3f}, of these on the wrong pair of arms {np.mean([x[0] != x[3] for x in T if x[2] >= 3]):.3f}, {np.mean([x[0] != x[3] for x in T if x[2] >= 9]):.3f}; share of the certain contacts (3) with a monomer as good on another arm or chromosome: real {np.mean([x[6] == 0 for x in R if x[2] >= 3]):.3f}, simulated {np.mean([x[6] == 0 for x in T if x[2] >= 3]):.3f}, simulated ones without it on the wrong pair {np.mean([x[0] != x[3] for x in T if x[2] >= 3 and x[6] > 0]):.4f}; monomers by length ({'/'.join(map(str, LEN))}) real {real.sum(1).round(3).tolist()} simulated without contacts {null.sum(1).round(3).tolist()}, by own edits ({'/'.join(map(str, ERR))}) real {real.sum(0).round(3).tolist()} simulated {null.sum(0).round(3).tolist()}")
class Map:
    def __init__(s, path, com, weight="read"):
        z = np.load(path); U = int(os.environ.get("UNIQUE", 0)); s.total = z["total"][int(weight != "contact")]; s.name = os.path.basename(path)[:-4]; s.A = list(z["arms"]); nA = len(s.A); dom, ar, cov, cyt = z["files"]; J = {frozenset((r["arm_a"], r["arm_b"])): float(r["mean_jaccard"]) for r in rd(ar) if r["arm_a"] != r["arm_b"]}; ix = {a: i for i, a in enumerate(s.A)}; D = list(rd(dom)); E = [(arm(d["end"]), d["chrom"]) for d in D]
        s.look, s.of = J, com; s.pairs = sorted({tuple(sorted((a, b))) for i, (a, c) in enumerate(E) for b, d in E[i + 1:] if a != b and c != d and frozenset((a, b)) in J and not (homologs(a, b) and not os.environ.get("WITHXY"))}); s.n = len(s.pairs); s.ab = np.array([(ix[a], ix[b]) for a, b in s.pairs]); look = np.full(nA * nA, -1); look[s.ab[:, 0] * nA + s.ab[:, 1]] = np.arange(s.n); s.J = np.array([J[frozenset(p)] for p in s.pairs])
        T, R = z["true"], z["real"]; T, R = T[T[:, 6] >= U], R[R[:, 6] >= U]; T[:, 5] *= T[:, 7] if os.environ.get("REWEIGHT") else 1; q = np.where(T[:, 0] >= 0, look[T[:, 0].astype(int)], -1); p = look[T[:, 3].astype(int)]; k = (q >= 0) & (p >= 0); s.tq, s.tk1, s.tx, s.tp, s.tk, s.tw = q[k], T[k, 1].astype(int), T[k, 2], p[k], T[k, 4].astype(int), T[k, 5]; s.exact = bool((T[:, 2] == 99).all())
        q = look[R[:, 0].astype(int)]; k = q >= 0; s.rq, s.rk, s.rx, s.rid = q[k], R[k, 1].astype(int), R[k, 2], R[k, 3].astype(int); s.rw = {"read": 1 / R[k, 4], "reads": 1 / R[k, 5], "contact": np.ones(k.sum())}[weight]
        s.cut = np.quantile(s.J[s.J > 0], [float(x) for x in os.environ.get("CUTS", ".5,.75").split(",")]); s.sim = np.digitize(s.J, s.cut, right=True); s.com = np.array([2 * (com.get(a, a) == com.get(b, b)) for a, b in s.pairs]); s.kind = z["kind"]; s.groups = list(z["groups"]); clen = {}
        for l in open(cyt): f = l.split("\t"); clen[f[0]] = max(clen.get(f[0], 0), int(f[2]))
        V = {r[0]: np.array([float(x) for x in r[1:]]) for r in list(csv.reader(open(cov), delimiter="\t"))[1:]}; g = np.array([[a[-1] == b[-1], abs(np.log10(clen[a[:-2]] / clen[b[:-2]])), *abs(V[a] - V[b])] for a, b in s.pairs], float); g = (g - g.mean(0)) / np.where(g.std(0) > 0, g.std(0), 1); Z = np.zeros((s.n, nA)); Z[np.arange(s.n), s.ab[:, 0]] = 1; Z[np.arange(s.n), s.ab[:, 1]] = 1; s.fix = np.hstack([np.ones((s.n, 1)), g, Z])
    def left(s, mode): return np.isin(s.kind, range(1, mode + 1))[s.ab].sum(1)
    def data(s, t, keep, W=None): k = (s.rx >= t) & keep[s.rq]; return np.bincount(s.rq[k], s.rw[k], s.n), np.bincount(s.rk[k], s.rw[k] * (1 if W is None else W[s.rq[k]]), NK)
def value(D, b, r): return sum((w * (y * np.log(E) - E)).sum() for y, w, E in ((y, w, np.maximum(M @ np.exp(X @ b[ix]) + F, 1e-300)) for M, X, y, w, ix, F in D)) - .5 * (r * b * b).sum()
def slope(D, b, r, info=True):
    H = np.diag(r).copy(); g = -r * b
    for M, X, y, w, ix, F in D:
        lam = np.exp(X @ b[ix]); E = np.maximum(M @ lam + F, 1e-300); Q = M @ (lam[:, None] * X); g[ix] += Q.T @ (w * (y / E - 1))
        if info: H[np.ix_(ix, ix)] += Q.T @ ((w / E)[:, None] * Q)
    return g, H
def solve(D, b, r, it=300):  # Levenberg-Marquardt on the Poisson likelihood
    mu = 0.0; c = value(D, b, r); g, H = slope(D, b, r)
    for _ in range(it):
        st = np.linalg.solve(H + mu * np.diag(np.diag(H)), g)
        if mu < 1e-6 and g @ st < 1e-10 * max(1, abs(c)): break
        v = value(D, b + st, r) if abs(st).max() < 20 else -np.inf
        if v >= c - 1e-10 * abs(c): b = b + st; c = v; g, H = slope(D, b, r); mu = 0 if mu < 1e-6 else mu / 10
        else: mu = max(mu * 8, 1e-5)
        assert mu < 1e9, "no step makes the likelihood larger"
    return b
def fit(maps, Y, C, keep, t, W=None, S=None, V=None, start=None, dist=True, free=None, tol=2e-4, limit=300, strict=True):
    """Y: (counts per placed pair, per placed distance class) of each map, C: columns of the class effects, keep: pairs that enter, W: weights of the placed pairs (pairs with weight 0 are left out), S: which simulated contacts,
    V: expected count of every simulated contact under an earlier fit, used for the contacts whose true pair is left out"""
    nc = C[0].shape[1]; free = nc if free is None else free; o = np.cumsum([nc] + [m.fix.shape[1] for m in maps]); r = np.full(o[-1], 1e-2); r[:free] = 1e-9; P = []; b = np.zeros(o[-1]); G = [np.ones(NK) for _ in maps]
    for i, m in enumerate(maps):
        w = np.ones(m.n) if W is None else W[i]; kp = keep[i] & (w > 0); s = (m.tx >= t) & kp[m.tq] & (True if S is None else S[i]); k = s & kp[m.tp]; u = s & ~kp[m.tp]; v = V[i][u] if V is not None else np.zeros(u.sum()); assert V is not None or not u.any(), "contacts from true pairs that are left out need V"
        cell, inv = np.unique(m.tq[k] * m.n + m.tp[k], return_inverse=True); P.append((m, m.tq[k], m.tk1[k], m.tp[k], m.tk[k], m.tw[k], w, cell // m.n, cell % m.n, inv, np.hstack([C[i], m.fix]), np.r_[np.arange(nc), np.arange(o[i], o[i + 1])], np.bincount(m.tq[u], v, m.n), np.bincount(m.tk1[u], v * w[m.tq[u]], NK), kp)); b[o[i]] = np.log(max(Y[i][0][kp].sum(), 1) / m.tw[k].sum())
    if start is not None: b, G = start[0].copy(), [g.copy() for g in start[1]]
    last = None
    for rounds in range(limit if dist else 1):
        D = []
        for g, (m, q, k1, p, k, tw, w, cq, cp, inv, X, ix, F0, F1, kp), (y, _) in zip(G, P, Y): M = sp.csr_matrix((np.bincount(inv, tw * g[k], len(cq)), (cq, cp)), shape=(m.n, m.n)); ok = kp & (np.asarray(M.sum(1)).ravel() > 0); D.append((M[ok], X, y[ok], w[ok], ix, F0[ok]))
        b = solve(D, b, r)
        if last is not None and abs(b[:free] - last).max() < tol: break
        d = np.inf if last is None else abs(b[:free] - last).max(); last = b[:free].copy()
        if dist:
            for i, (m, q, k1, p, k, tw, w, cq, cp, inv, X, ix, F0, F1, kp) in enumerate(P):
                lam = tw * G[i][k] * np.exp(X[p] @ b[ix]) * w[q]; u = np.bincount(k, lam, NK); f = (np.bincount(k, lam * ((Y[i][1] + .5) / (np.bincount(k1, lam, NK) + F1 + .5))[k1], NK) + .5) / (u + .5); G[i] = G[i] * f ** (1 if rounds < 20 else .5 if rounds < 80 else .2); G[i] /= (G[i] * u).sum() / u.sum()
    assert not strict or not dist or rounds < limit - 1 or d < .01, f"distance classes did not converge, last change {d}"
    return (b, G) if strict else (b, G, not dist or rounds < limit - 1 or d < .01)
def expected(maps, C, b, G):  # of every simulated contact under a fit
    nc = C[0].shape[1]; o = np.cumsum([nc] + [m.fix.shape[1] for m in maps]); return [m.tw * G[i][m.tk] * np.exp(np.hstack([C[i], m.fix])[m.tp] @ b[np.r_[np.arange(nc), np.arange(o[i], o[i + 1])]]) for i, m in enumerate(maps)]
cols = lambda x, lev: np.array([x == v for v in lev], float).T
class Setting:
    """the maps, one threshold, one set of arms that are left out, with the expected contacts from the true pairs that are left out"""
    def __init__(s, maps, t, mode, Y=None, S=None):
        s.maps, s.t, s.S = maps, t, S; s.all = [np.ones(m.n, bool) for m in maps]; s.keep = [m.left(mode) == 0 for m in maps]; Y0 = Y or [m.data(t, k) for m, k in zip(maps, s.all)]; s.share = [0.0] * len(maps)
        s.V = None
        if mode:  # fit of all the arms, every group of pairs (no, one, two arms left out) with its own level and classes
            C = [np.hstack([cols(m.sim, (2, 1)) * (m.left(mode) == g)[:, None] for g in (0, 1, 2)] + [cols(m.left(mode), (1, 2))]) for m in maps]; b, G = fit(maps, Y0, C, s.all, t, S=S, free=2); s.V = expected(maps, C, b, G)
        s.Y = [(y * k, m.data(t, k)[1] if Y is None else d) for m, k, (y, d) in zip(maps, s.keep, Y0)]
        if mode: s.share = [v[(m.tx >= t) & k[m.tq] & ~k[m.tp] & (True if S is None else S[i])].sum() / y[0].sum() for i, (m, k, v, y) in enumerate(zip(maps, s.keep, s.V, s.Y))]
    def values(s, C, b, G): return [np.where(k[m.tp], e, 0 if s.V is None else s.V[i]) for i, (m, k, e) in enumerate(zip(s.maps, s.keep, expected(s.maps, C, b, G)))]  # fitted pairs from this fit, the others from the fit of all the arms
    def fit(s, x, lev, **a): return fit(s.maps, s.Y, [cols(v, lev) for v in x], s.keep, s.t, S=s.S, V=s.V, **a)
def permuted(maps, what, rng):  # classes of the pairs of every map after one permutation of the arms inside their group. The same one for all the maps: they share the similarity of the arms, permutations of their own would average out
    kind = {a: k for m in maps for a, k in zip(m.A, m.kind)}; q = {}; J = {k: v for m in maps for k, v in m.look.items()}
    for g in sorted(set(kind.values())): A = sorted(a for a in kind if kind[a] == g); q.update(zip(A, rng.permutation(A).tolist()))
    def cls(m, a, b): a, b = q[a], q[b]; v = J.get(frozenset((a, b))); return 0 if v is None or homologs(a, b) and not os.environ.get("WITHXY") else int(np.digitize(v, m.cut, right=True)) if what == "sim" else 2 * (m.of.get(a, a) == m.of.get(b, b))
    return [np.array([cls(m, a, b) for a, b in m.pairs]) for m in maps]
def _perm(a): seed, what = a; s, base = GL; return s.fit(permuted(s.maps, what, np.random.default_rng(seed)), (2, 1) if what == "sim" else (2,), dist=False, start=(base[what][3], base[what][2]))[0][0]
def _boot(a):
    seed, what = a; s, base = GL; rng = np.random.default_rng(seed); arms = sorted({x for m in s.maps for x in m.A}); c = dict(zip(arms, np.bincount(rng.integers(len(arms), size=len(arms)), minlength=len(arms)))); W = []; Y = []
    for m, k, (y, d) in zip(s.maps, s.keep, s.Y): w = np.array([c[a] * c[b] for a, b in m.pairs], float); W.append(w); Y.append((y, m.data(s.t, k, w)[1]))
    return fit(s.maps, Y, base[what][4], s.keep, s.t, W=W, V=base[what][5], start=base[what][:2], tol=2e-3, limit=60, strict=False)[::2]
def _jack(a):  # without one arm in every map, the contacts expected from its true pairs stay fixed
    x, what = a; s, base = GL; W = []; Y = []
    for m, k, (y, d) in zip(s.maps, s.keep, s.Y): w = np.array([x not in p for p in m.pairs], float); W.append(w); Y.append((y, m.data(s.t, k, w)[1]))
    return fit(s.maps, Y, base[what][4], s.keep, s.t, W=W, V=base[what][5], start=base[what][:2], tol=1e-3, limit=100, strict=False)[::2]
def true_share(s, C, b, G):  # expected true contacts placed between two arms, recognized or not, over all the contacts placed between two arms
    return [e.sum() / m.total for m, e in zip(s.maps, expected(s.maps, C, b, G))]
def interval(v, full):  # 95% interval on the log scale from the values without one arm
    n = len(v); se = np.sqrt((n - 1) / n * ((v - v.mean()) ** 2).sum()); q = student.ppf(.975, n - 1); return se, np.exp(full - q * se), np.exp(full + q * se)
def _half(seed):  # noise of the simulated contacts: ratio with one random half of them (nan when the distance classes do not settle, few reads)
    s, base = GL; rng = np.random.default_rng(seed); S = [rng.random(len(m.tq)) < .5 for m in s.maps]; out = []
    for h in (S, [~x for x in S]): z = fit(s.maps, s.Y, [cols(m.sim, (2, 1)) for m in s.maps], s.keep, s.t, S=h, V=s.V, start=base["sim"][:2], strict=False); out.append(z[0][0] if z[2] else np.nan)
    return out
def ratio(maps, t, mode, NP, NB, names, weight):
    global GL
    for S in ([maps] if len(maps) > 1 else []) + [[m] for m in maps]:
        t0 = time.time(); s = Setting(S, t, mode); base = {}
        for what, lev in (("sim", (2, 1)), ("com", (2,))):
            x = [getattr(m, what) for m in S]; b, G = s.fit(x, lev); b0, G0 = s.fit([np.zeros(m.n) for m in S], lev); C = [cols(v, lev) for v in x]; base[what] = (b, G, G0, b0, C, s.values(C, b, G))  # b0, G0: without the classes
        GL = (s, base); txt = []
        with Pool(CPUS) as p:
            for what, lab in (("sim", "most similar quarter / lower class"), ("com", "same community / other pairs")):
                b, G, G0, b0 = base[what][:4]; x = [getattr(m, what) for m in S]; obs = s.fit(x, (2, 1) if what == "sim" else (2,), dist=False, start=(b0, G0))[0][0]; t1 = time.time(); P = np.array(p.map(_perm, [(10 ** 6 + i, what) for i in range(NP)], chunksize=5)); t2 = time.time(); B = p.map(_boot, [(i, what) for i in range(NB)], chunksize=5); bad = [x[0][0] for x in B if not x[1]]; B = np.array([x[0][0] for x in B])
                arms = sorted({m.A[i] for m, k in zip(S, s.keep) for i in np.unique(m.ab[k])}); K = p.map(_jack, [(x, what) for x in arms], chunksize=1); v = np.array([x[0][0] for x in K]); se, lo, hi = interval(v, b[0]); i, j = v.argmin(), v.argmax(); moving = [a for a, x in zip(arms, K) if not x[1]]
                put(S, t, mode, weight, **{f"{what}_{k}": v_ for k, v_ in dict(ratio=np.exp(b[0]), low=lo, high=hi, se=se, arms=len(arms), min=np.exp(v[i]), min_arm=arms[i], max=np.exp(v[j]), max_arm=arms[j]).items()})
                if what == "sim": put(S, t, mode, weight, third_ratio=np.exp(b[1]))
                if NP: put(S, t, mode, weight, **{f"{what}_{k}": v_ for k, v_ in dict(p=(1 + (abs(P) >= abs(obs) - 1e-12).sum()) / (NP + 1), permutations=NP, perm_median=np.exp(np.median(P)), perm_low=np.exp(np.percentile(P, 2.5)), perm_high=np.exp(np.percentile(P, 97.5))).items()})
                txt.append(f"{lab} {np.exp(b[0]):.2f} ({lo:.2f}-{hi:.2f}, jackknife over {len(arms)} arms, standard error of the log {se:.3f}, without one arm {np.exp(v[i]):.2f} {arms[i]} to {np.exp(v[j]):.2f} {arms[j]}{', still moving ' + ' '.join(moving) if moving else ''})" + (f", bootstrap over the arms {np.exp(np.percentile(B, 2.5)):.2f}-{np.exp(np.percentile(B, 97.5)):.2f}, median {np.exp(np.median(B)):.2f}, still moving {len(bad)} of {NB}" if NB else "") + (f", p {(1 + (abs(P) >= abs(obs) - 1e-12).sum()) / (NP + 1):.4f} (permuted median {np.exp(np.median(P)):.2f}, 95% {np.exp(np.percentile(P, 2.5)):.2f}-{np.exp(np.percentile(P, 97.5)):.2f})" if NP else "") + (f", third quarter / lower class {np.exp(b[1]):.2f}" if what == "sim" else "") + f" [{t2 - t1:.0f} s permutations, {time.time() - t2:.0f} s intervals]")
            exact = S[0].exact; h = np.full((16, 2), np.nan) if exact else np.array(p.map(_half, range(16))); sh = f" | share of the contacts between arms that are true {', '.join(f'{x:.4f}' for x in true_share(s, base['sim'][4], *base['sim'][:2]))}" if not mode and not exact else ""
        w = [m.data(t, k)[0].sum() for m, k in zip(S, s.keep)]; none = []
        for m, k in zip(S, s.keep): z = np.bincount(m.tq[m.tx >= t], minlength=m.n) > 0; i = (m.rx >= t) & k[m.rq] & ~z[m.rq]; none.append(m.rw[i].sum())
        put(S, t, mode, weight, pairs=sum(k.sum() for k in s.keep), pairs_top=sum(((m.sim == 2) & k).sum() for m, k in zip(S, s.keep)), pairs_community=sum(((m.com == 2) & k).sum() for m, k in zip(S, s.keep)), sim_noise=np.nanstd(h[:, 0] - h[:, 1]) / 2)
        for m, k, x, y, z_ in zip(S, s.keep, w, s.share, none): put([m], t, mode, weight, reads=len(set(m.rid[(m.rx >= t) & k[m.rq]].tolist())), weights=x, share_from_left_out=y, weight_not_used=z_) if len(S) == 1 else None
        if not mode and not exact: put(S, t, mode, weight, **{f"true_share_{m.name}": x for m, x in zip(S, true_share(s, base["sim"][4], *base["sim"][:2]))})
        log(f"{' + '.join(m.name for m in S)} | {names} | reads {', '.join(str(len(set(m.rid[(m.rx >= t) & k[m.rq]].tolist()))) for m, k in zip(S, s.keep))}, weights {', '.join(f'{x:.0f}' for x in w)}, pairs {sum(k.sum() for k in s.keep)} (top {sum(((m.sim == 2) & k).sum() for m, k in zip(S, s.keep))}, one community {sum(((m.com == 2) & k).sum() for m, k in zip(S, s.keep))}), expected from pairs left out {', '.join(f'{x:.3f}' for x in s.share)}, weight on pairs without simulated contacts (not used) {', '.join(f'{x:.1f}' for x in none)} | " + " | ".join(txt) + f" | standard deviation (log) from the simulated contacts {np.nanstd(h[:, 0] - h[:, 1]) / 2:.3f}, mean of the halves {np.exp(np.nanmean(h)):.2f}{f', halves that did not settle {np.isnan(h).sum()} of 32' if not exact and np.isnan(h).any() else ''}{sh} | {time.time() - t0:.0f} s")
def _known(a):  # one set of maps with a planted ratio: draws from the simulated contacts with the arm effects, covariates and distances of the real maps, analysed with a resample of the simulated contacts (as noisy as the real simulation)
    seed, R, SD = a; maps, t, mode, null, N = GL; rng = np.random.default_rng(seed); Y = []; drawn = []; made = 0; new = []; b, G = null; o = np.cumsum([1] + [m.fix.shape[1] for m in maps]); z = dict(zip(sorted({x for m in maps for x in m.A}), rng.normal(0, SD, 99)))
    for i, m in enumerate(maps):
        h = rng.random(len(m.tq)) < .5; H, c = (h, ~h * 1.0) if os.environ.get("HALVES") else (np.ones(len(h), bool), np.ones(len(h)) if m.exact else rng.poisson(1, len(h)) * 1.0); n_ = copy.copy(m); n_.tw = m.tw * c; new.append(n_)
        lam = H * m.tw * G[i][m.tk] * np.exp(m.fix[m.tp] @ b[o[i]:o[i + 1]] + (np.log(R) + np.array([z[x] + z[y] for x, y in m.pairs])[m.tp]) * ((m.sim == 2) + .5 * (m.sim == 1))[m.tp]); k = m.tx >= t; f = N[i] / lam[k].sum(); n = rng.poisson(lam * f * k); made += lam.sum() * f; drawn.append(n); Y.append((np.bincount(m.tq, n, m.n), np.bincount(m.tk1, n * (m.left(mode) == 0)[m.tq], NK)))
    s = Setting(new, t, mode, Y=Y); C = [cols(m.sim, (2, 1)) for m in maps]; b, G = s.fit([m.sim for m in maps], (2, 1)); V = s.values(C, b, G); v = []
    for x in sorted({m.A[j] for m, k in zip(maps, s.keep) for j in np.unique(m.ab[k])}) if NOJACK == 0 else []:
        W = [np.array([x not in p for p in m.pairs], float) for m in maps]; Z = [(y, np.bincount(m.tk1, n * (k & (w > 0))[m.tq], NK)) for m, n, w, k, (y, _) in zip(maps, drawn, W, s.keep, Y)]; v.append(fit(new, Z, C, s.keep, t, W=W, V=V, start=(b, G), tol=2e-3, limit=60, strict=False)[0][0])
    se, lo, hi = interval(np.array(v), b[0]) if v else (np.nan,) * 3; return b[0], lo, hi, sum(e.sum() for e in expected(new, C, b, G)) / made if not mode else np.nan
if __name__ == "__main__":
    print("#", " ".join(sys.argv), "CPUs", CPUS, flush=True); cmd = sys.argv[1]
    if cmd == "table":
        open(f"{sys.argv[3]}/maps.txt", "w").close()
        for r in rd(sys.argv[2]): table(r, sys.argv[3])
        sys.exit()
    out, com, t, mode = sys.argv[2], {list(r.values())[0].replace("_parm", "_p").replace("_qarm", "_q"): list(r.values())[1] for r in rd(sys.argv[3])}, int(sys.argv[4]), int(sys.argv[5]); ORDER = open(f"{out}/maps.txt").read().split()
    weight = sys.argv[8] if cmd == "ratio" and len(sys.argv) > 8 else "read"; maps = [Map(f"{out}/{n}.npz", com, weight) for n in ORDER]
    for m in maps if os.environ.get("CUTKEPT") else []: m.cut = np.quantile(m.J[(m.J > 0) & (m.left(mode) == 0)], [float(x) for x in os.environ.get("CUTS", ".5,.75").split(",")]); m.sim = np.digitize(m.J, m.cut, right=True)
    names = f"{t} or more extra edits, " + (f"without {' and '.join(maps[0].groups[:mode])}" if mode else "all arms")
    if cmd == "ratio": ratio(maps, t, mode, int(sys.argv[6]), int(sys.argv[7]), names + f", weight {weight}" + "".join(f", {k} {os.environ[k]}" for k in ("UNIQUE", "REWEIGHT", "CUTS", "CUTKEPT") if os.environ.get(k)), weight)
    if cmd == "known":
        for S in [maps] + [[m] for m in maps]:
            N = [(lambda w: w.sum() ** 2 / (w ** 2).sum())(np.bincount(m.rid[m.rx >= t], m.rw[m.rx >= t])) for m in S]; null = fit(S, [m.data(t, np.ones(m.n, bool)) for m in S], [np.zeros((m.n, 1)) for m in S], [np.ones(m.n, bool) for m in S], t); GL = (S, t, mode, null, N)
            with Pool(CPUS) as p:
                for R in map(float, sys.argv[7].split(",")):
                    for SD in map(float, (sys.argv[8] if len(sys.argv) > 8 else "0").split(",")): v = np.array(p.map(_known, [(i, R, SD) for i in range(int(sys.argv[6]))], chunksize=1)); q = np.exp(v[:, 0]); put(S, t, mode, weight, **{f"known_{R:g}_{SD:g}_{k}": x for k, x in dict(draws=len(q), median=np.median(q), low=np.percentile(q, 2.5), high=np.percentile(q, 97.5), interval_above=np.mean(v[:, 1] > R), interval_below=np.mean(v[:, 2] < R), interval_above_1=np.mean(v[:, 1] > 1), true_share=np.median(v[:, 3])).items()}); log(f"{' + '.join(m.name for m in S)} | {names} | reads (effective) {', '.join(f'{x:.0f}' for x in N)} | planted {R}, standard deviation of the arms {SD}: median {np.median(q):.2f}, 95% {np.percentile(q, 2.5):.2f}-{np.percentile(q, 97.5):.2f}, intervals above {R} {np.mean(v[:, 1] > R):.3f}, below {np.mean(v[:, 2] < R):.3f}, intervals above 1 {np.mean(v[:, 1] > 1):.3f}, median interval {np.median(v[:, 1]):.2f}-{np.median(v[:, 2]):.2f}" + ("" if mode else f", total of true contacts, estimate / truth median {np.median(v[:, 3]):.3f}, 95% {np.percentile(v[:, 3], 2.5):.3f}-{np.percentile(v[:, 3], 97.5):.3f}"))
    if cmd == "leave":
        s = Setting(maps, t, mode); C = [cols(m.sim, (2, 1)) for m in maps]; b, G = s.fit([m.sim for m in maps], (2, 1)); V = s.values(C, b, G); full = np.exp(b[0]); arms = sorted({a for m in maps for a, k in zip(m.A, m.kind) if k not in range(1, mode + 1)}); log(f"{names} | all {full:.2f}")
        groups = {"arm": {a: {a} for a in arms}, "chromosome": {c: {a for a in arms if a[:-2] == c} for c in {a[:-2] for a in arms}}, "community": {c: {a for a in arms if com[a] == c} for c in {com[a] for a in arms}}}
        def one(x): W = [np.array([a not in x and b not in x for a, b in m.pairs], float) for m in maps]; Y = [(y, m.data(t, k, w)[1]) for m, k, (y, _), w in zip(maps, s.keep, s.Y, W)]; return np.exp(fit(maps, Y, C, s.keep, t, W=W, V=V, start=(b, G))[0][0])
        for g, d in groups.items(): v = sorted((one(x), k) for k, x in d.items()); put(maps, t, mode, weight, **{f"without_{g}_{k}": x for k, x in dict(n=len(v), min=v[0][0], min_name=v[0][1], max=v[-1][0], max_name=v[-1][1]).items()}); log(f"{names} | without one {g}: {v[0][0]:.2f} ({v[0][1]}) to {v[-1][0]:.2f} ({v[-1][1]}), next lowest {v[1][0]:.2f} ({v[1][1]}), {len(v)} tests")
        v = []
        for i, m in enumerate(maps): x = [n for j, n in enumerate(maps) if j != i]; q = Setting(x, t, mode); v.append((np.exp(q.fit([n.sim for n in x], (2, 1))[0][0]), m.name)); put(maps, t, mode, weight, **{f"without_map_{m.name}": v[-1][0]})
        log(f"{names} | without one map: " + ", ".join(f"{a:.2f} ({b})" for a, b in v))
        if not mode:
            for S in [maps] + [[m] for m in maps]:
                x = [np.where(m.left(1) == 2, 3, m.sim) for m in S]; q = Setting(S, t, 0); b = q.fit(x, (2, 1, 3))[0]; put(S, t, 0, weight, acro_apart_ratio=np.exp(b[0]), acro_pairs_ratio=np.exp(b[2]), acro_pairs=sum((v == 3).sum() for v in x)); log(f"{names} | {' + '.join(m.name for m in S)} | pairs of two acrocentric short arms as their own class: most similar quarter {np.exp(b[0]):.2f}, two acrocentric short arms {np.exp(b[2]):.2f} times the lower class ({sum((v == 3).sum() for v in x)} pairs)")
