#!/usr/bin/env python3
"""Control of the unique-bin analysis (unique_bins_contacts.py): does the association fall because the kept bins are unique, or because few bins are kept?
In every region we keep as many 50 kb bins as the region has unique ones, drawn at random among all its bins, rebuild the arm matrix in the same way (balanced contacts, sum per pair of regions of
different chromosomes, divided by the kept bp of the two ends, mean over haplotypes) and compute the same Spearman correlation with the sequence similarity, N times. Unique bins also hold fewer contacts, so
we repeat the draws keeping each contact with the probability that leaves as many contacts as the unique bins hold.
usage: unique_bins_random.py ARM_DIST N NAME=MCOOL:BINS_TSV:REGIONS_TSV ... > OUT (BINS_TSV and REGIONS_TSV are outputs of unique_bins_contacts.py)"""
import collections, csv, re, sys, time
import numpy as np, cooler
from scipy.stats import rankdata
RES = 50000; N = int(sys.argv[2]); log = lambda m: print(f"[{time.strftime('%F %T')}] {m}", file=sys.stderr, flush=True)
r = list(csv.reader(open(sys.argv[1]), delimiter="\t")); dl = r[0][1:]; D = np.array([[float(x) for x in y[1:]] for y in r[1:]]); D = (D + D.T) / 2
print("map\tbins\tdraws\tarms\tpairs\trho_median\trho_p2.5\trho_p97.5\tdraws_at_or_below_unique\traw_contacts_median")
for spec in sys.argv[3:]:
    name, rest = spec.split("=", 1); mc, bins, regs = rest.split(":")
    uniq = {(x["chrom"], int(x["bin_start"]) // RES) for x in csv.DictReader(open(bins), delimiter="\t") if x["unique"] == "1"}
    R = [(x["arm"], x["chrom"], int(x["start"]), int(x["end"])) for x in csv.DictReader(open(regs), delimiter="\t")]
    B = [list(range(s // RES, (e - 1) // RES + 1)) for _, c, s, e in R]; U = [np.array([(c, b) in uniq for b in bb]) for (_, c, s, e), bb in zip(R, B)]
    W = [np.array([min(e, (b + 1) * RES) - max(s, b * RES) for b in bb], float) for (_, c, s, e), bb in zip(R, B)]
    keep = [i for i in range(len(R)) if U[i].any()]; clr = cooler.Cooler(f"{mc}::/resolutions/{RES}"); bal, raw = clr.matrix(balance=True), clr.matrix(balance=False); P = {}
    for x, i in enumerate(keep):
        for j in keep[x + 1:]:
            if R[i][1] != R[j][1]:
                q = [f"{c}:{s}-{e}" for _, c, s, e in (R[i], R[j])]; P[i, j] = np.nan_to_num(bal.fetch(*q)), raw.fetch(*q)
    log(f"{name}: regions {len(R)}, with unique bins {len(keep)}, unique bins {sum(int(U[i].sum()) for i in keep)} of {sum(len(U[i]) for i in keep)} there, pairs of regions {len(P)}")
    arm = lambda i: re.sub(r"_(MATERNAL|PATERNAL)_", "_", R[i][0]); arms = sorted({arm(i) for i in keep} & set(dl)); copies = collections.Counter(arm(i) for i in range(len(R))); base = lambda a: a.split("_")[0]
    def rho(M, keep_p=1):
        C = collections.defaultdict(list); n = 0
        for (i, j), (b, w) in P.items():
            if base(arm(i)) == base(arm(j)): continue  # homologs and the two ends of a chromosome
            if keep_p < 1: x = rng.binomial(w, keep_p); b = b * x / np.maximum(w, 1); w = x
            C[tuple(sorted((arm(i), arm(j))))].append(M[i] @ b @ M[j] / ((M[i] * W[i]).sum() + (M[j] * W[j]).sum())); n += M[i] @ w @ M[j]
        C = {k: sum(v) / (copies[k[0]] * copies[k[1]]) for k, v in C.items()};  # mean over all haplotype pairs, zero for an end without kept bins, as in the published matrix
        live = {a for k, v in C.items() if v > 0 for a in k}; K = [k for k in C if set(k) <= live and set(k) <= set(arms)]
        s = [1 - D[dl.index(a), dl.index(b)] for a, b in K]; return np.corrcoef(rankdata(s), rankdata([C[k] for k in K]))[0, 1], n, len({a for k in K for a in k}), len(K)
    u = rho({i: U[i].astype(float) for i in keep}); print(name, "unique", 1, u[2], u[3], f"{u[0]:.3f}", "", "", "", int(u[1]), sep="\t")
    f = rho({i: np.ones(len(U[i])) for i in keep}); print(name, "all bins of the same ends", 1, f[2], f[3], f"{f[0]:.3f}", "", "", "", int(f[1]), sep="\t")
    rng = np.random.default_rng(1); Z, T = [], []
    for _ in range(N):
        M = {}
        for i in keep: M[i] = np.zeros(len(U[i])); M[i][rng.choice(len(U[i]), int(U[i].sum()), replace=False)] = 1
        Z.append(rho(M)); T.append(rho(M, min(1, u[1] / max(Z[-1][1], 1))))
    for lab, Y in (("random, as many bins as unique", Z), ("random, as many bins and contacts as unique", T)):
        z = np.array([x[0] for x in Y]); ok = ~np.isnan(z); med = lambda k: int(np.median([x[k] for x in Y])); print(name, lab, int(ok.sum()), med(2), med(3), *(f"{np.percentile(z[ok], q):.3f}" for q in (50, 2.5, 97.5)), int((z[ok] <= u[0]).sum()), med(1), sep="\t")
    log(f"{name} done")
