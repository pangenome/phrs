"""Correlation in the uniquely mappable 50 kb bins (unique_bins_contacts.py) in the real map and in reads simulated without any contact between chromosomes.
Simulated pairs are counted in the bins where their mates were placed and multiplied by the balancing weights of the real map. usage: unique_bins_free.py ARM_DIST NAME MCOOL BINS_TSV REGIONS_TSV EVAL_READS_TSV..."""
import collections, csv, re, sys, numpy as np, cooler
from scipy.stats import rankdata
RES = 50000; dist, name, mc, bins, regs, *sims = sys.argv[1:]; r = list(csv.reader(open(dist), delimiter="\t")); dl = r[0][1:]; D = np.array([[float(x) for x in y[1:]] for y in r[1:]]); D = (D + D.T) / 2
uniq = {(x["chrom"], int(x["bin_start"]) // RES) for x in csv.DictReader(open(bins), delimiter="\t") if x["unique"] == "1"}
R = [(x["arm"], x["chrom"], int(x["start"]), int(x["end"])) for x in csv.DictReader(open(regs), delimiter="\t")]; B = [list(range(s // RES, (e - 1) // RES + 1)) for _, c, s, e in R]
W = [np.array([min(e, (b + 1) * RES) - max(s, b * RES) for b in bb], float) for (_, c, s, e), bb in zip(R, B)]; U = [np.array([(c, b) in uniq for b in bb], float) for (_, c, s, e), bb in zip(R, B)]
clr = cooler.Cooler(f"{mc}::/resolutions/{RES}"); w = [clr.bins().fetch(f"{c}:{s}-{e}")["weight"].fillna(0).to_numpy() for _, c, s, e in R]; bal, raw = clr.matrix(balance=True), clr.matrix(balance=False)
where = collections.defaultdict(list); [where[c, b].append((i, k)) for i, ((_, c, _, _), bb) in enumerate(zip(R, B)) for k, b in enumerate(bb)]
arm = lambda i: re.sub(r"_(MATERNAL|PATERNAL)_", "_", R[i][0]); base = lambda a: a.split("_")[0]; copies = collections.Counter(arm(i) for i in range(len(R)))
def rho(P, M):
    keep = [i for i in range(len(R)) if U[i].any()]; C = collections.defaultdict(list); n = 0
    for x, i in enumerate(keep):
        for j in keep[x + 1:]:
            if base(arm(i)) == base(arm(j)): continue
            b, q = P(i, j); C[tuple(sorted((arm(i), arm(j))))].append(M[i] @ b @ M[j] / ((M[i] * W[i]).sum() + (M[j] * W[j]).sum())); n += M[i] @ q @ M[j]
    C = {k: sum(v) / (copies[k[0]] * copies[k[1]]) for k, v in C.items()}; live = {a for k, v in C.items() if v > 0 for a in k}; K = [k for k in C if set(k) <= live and set(k) <= set(dl)]
    return (np.corrcoef(rankdata([1 - D[dl.index(a), dl.index(b)] for a, b in K]), rankdata([C[k] for k in K]))[0, 1] if len(K) > 3 else np.nan), int(n), len({a for k in K for a in k}), len(K)
real = lambda i, j: (np.nan_to_num(bal.fetch(*[f"{c}:{s}-{e}" for _, c, s, e in (R[i], R[j])])), raw.fetch(*[f"{c}:{s}-{e}" for _, c, s, e in (R[i], R[j])])); one = [np.ones(len(u)) for u in U]
print("map\tsource\tbins\trho\traw_contacts\tarms\tpairs"); pr = lambda s, k, v: print(name, s, k, f"{v[0]:.3f}", *v[1:], sep="\t", flush=True)
pr("real", "unique", rho(real, U)); pr("real", "all bins of the same ends", rho(real, one))
for f in sims:
    H = {}; first = {}; n = 0
    with open(f) as o:
        h = o.readline().rstrip("\n").split("\t"); ir, ic, ip = (h.index(k) for k in ("read", "assigned_chrom", "assigned_pos"))
        for l in o:
            c = l.rstrip("\n").split("\t"); k = (c[ic], (int(c[ip]) - 1) // RES)
            if c[ir] not in first: first[c[ir]] = k; continue
            a = first.pop(c[ir]); n += 1
            for i, x in where.get(a, ()):
                for j, y in where.get(k, ()):
                    if R[i][1] != R[j][1]:
                        p, q, u, v = (i, j, x, y) if i < j else (j, i, y, x); H.setdefault((p, q), np.zeros((len(B[p]), len(B[q]))))[u, v] += 1
    sim = lambda i, j: (lambda m: (m * w[i][:, None] * w[j][None], m))(H.get((i, j), np.zeros((len(B[i]), len(B[j])))))
    print(f, n, "pairs, reads without a mate", len(first), file=sys.stderr); s = "simulated without contacts, " + f.split("/")[-2]; pr(s, "unique", rho(sim, U)); pr(s, "all bins of the same ends", rho(sim, one))
