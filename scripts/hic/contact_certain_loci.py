#!/usr/bin/env python3
"""Certain contacts of the PHR loci and of the matched duplications far from the telomeres (Referee 1, major point 5), both with the loci and the similarity of sd_contact_correlation.py --phr-matched-only. A contact is certain when no
sequence of the genome holds both monomers with fewer than EXTRA extra edits (contact_genome_check.py) and both have at most 10 own edits. Density of a pair of loci on different chromosomes (homologs count as one) = reads with a certain
contact / (pairs of 5 kb bins x share of true contacts that the check recognizes, from all pairs of the simulated monomers of the two loci, contact_monomers.py). Pairs with a share below 10% are left out.
For each set: density in classes of similarity (Jaccard, 0 when absent) and the ratio of the density above 0.05 to the density up to 0.05 with one effect per locus, fitted together with the ratio (Poisson model, as matrix balancing:
some loci touch everything more than others), 95% interval from 20,000 bootstraps of the loci (a draw without a contact above 0.05 counts as ratio 0). Known answers with the locus effects, the overdispersion and the number of reads of the real set: no link (ratio 1), and for the control the
ratio of the PHRs (what the control would show with the link of the PHRs). The shares of one half of the simulated monomers make the draws, those of the other half correct them. Every molecule counts
once, and pairs whose mates overlap are never certain (contact_copies.py). usage: contact_certain_loci.py PHR_DOMAINS PHR_CHECK PHR_READS CONTROL_DOMAINS CONTROL_CHECK CONTROL_READS MONOMERS SIMILARITY_TSV_GZ (READS: comma lists of read tables) [PAIRS_TSV of sd_contact_correlation.py, to check the similarities]
 Environment: RESULT=FILE gets the main numbers, one per row (extra edits, set, quantity, value)"""
import collections, csv, gzip, os, sys, numpy as np
from multiprocessing import Pool
from contact_copies import copies
pd, pc, pr, cd, cc, cr, mono, simf = sys.argv[1:9]; csv.field_size_limit(10**7); base = lambda c: c.removesuffix("_MATERNAL").removesuffix("_PATERNAL"); rng = np.random.default_rng(1); ED = [0, 1e-12, .05, .2, 1.01]; CL = ["0", "to 0.05", "to 0.2", "above 0.2"]
name = lambda x: x.split("#")[-1]; J = {}; put = lambda t, k, **v: open(os.environ.get("RESULT", os.devnull), "a").writelines(f"{t}\t{k}\t{a}\t{b}\n" for a, b in v.items()); pct = lambda v, q: np.nanpercentile(v, q, method="nearest"); pc_ = lambda v: dict(low=pct(v, 2.5), high=pct(v, 97.5))
with gzip.open(simf, "rt") as f:
    h = f.readline().rstrip("\n").split("\t"); ja = h.index("jaccard.similarity")
    for l in f: x = l.split("\t"); J[name(x[0]), name(x[1])] = J[name(x[1]), name(x[0])] = float(x[ja])
if len(sys.argv) > 9: R = list(csv.DictReader(open(sys.argv[9]), delimiter="\t")); bad = sum(abs(J.get((name(r["locus_a"]), name(r["locus_b"])), 0.) - float(r["jaccard"])) > 1e-9 for r in R); print(f"similarity of {len(R)} pairs of {sys.argv[9].split('/')[-1]}: {bad} different"); assert not bad
G = collections.defaultdict(list); tot = collections.Counter(); chroms = {}
for m in csv.DictReader(open(mono), delimiter="\t"):
    tot[m["end"]] += 1
    if m["extra"] != ".":
        d = {}
        for c, e in (z.rsplit(":", 1) for z in m["extra"].split(",")): c = chroms.setdefault(base(c), len(chroms)); d[c] = min(d.get(c, 99), int(e))
        G[m["end"]].append(d)
def table(v):
    M = np.full((len(v), len(chroms)), 9, dtype=np.uint8)
    for i, d in enumerate(v): M[i, list(d)] = list(d.values())
    return M
class Set:
    def __init__(s, dom, check, reads):
        D = list(csv.DictReader(open(dom), delimiter="\t")); s.L = [d["end"] for d in D]; s.n = len(D); ix = {e: i for i, e in enumerate(s.L)}; z = np.array([(int(d["phr_end"]) - int(d["phr_start"])) / 5000 for d in D]); b = np.array([base(d["chrom"]) for d in D]); s.u = np.triu_indices(s.n, 1)
        k = b[s.u[0]] != b[s.u[1]]; s.u = (s.u[0][k], s.u[1][k]); s.N = z[s.u[0]] * z[s.u[1]]; s.J = np.array([J.get((s.L[i], s.L[j]), 0.) for i, j in zip(*s.u)]); s.c = np.digitize(s.J, ED) - 1; at = {(i, j): p for p, (i, j) in enumerate(zip(*s.u))}; s.all = 0; s.cert = {3: [], 9: []}; F = reads.split(","); G_ = collections.defaultdict(list); use = collections.defaultdict(list); C = []
        for f, t in enumerate(F):
            for x in csv.DictReader(gzip.open(t, "rt"), delimiter="\t"):
                if x["region"] == "PHR": G_[f, x["read"]].append((x["end"], x["chrom"]))
        Q = [(r, i, j, x[0], y[0]) for r, v in G_.items() for i, x in enumerate(v) for j, y in enumerate(v[i + 1:], i + 1) if x[1] != y[1]]; K = list(csv.DictReader(open(check), delimiter="\t")); assert len(Q) == len(K) and all(k["end_a"] == q[3] and k["end_b"] == q[4] for q, k in zip(Q, K)), f"{check}: reads and check do not match ({len(Q)}, {len(K)})"
        for (rd, m, n, *_), r in zip(Q, K):
            i, j = ix[r["end_a"]], ix[r["end_b"]]; p = at.get((min(i, j), max(i, j)))
            if p is None: continue
            s.all += 1
            if int(r["extra_edits"]) >= 3 and max(int(r["edits_a"]), int(r["edits_b"])) <= 10: use[rd].append((m, n)); C.append((p, rd, int(r["extra_edits"])))
        out = set.union(*copies(F, use)); s.cert = {t: [(p, rd) for p, rd, e in C if e >= t and rd not in out] for t in s.cert}
        T = [table(G[e]) for e in s.L]; f = np.array([len(G[e]) / max(tot[e], 1) for e in s.L]); s.mono = np.array([len(x) for x in T]); s.R = {}
        P = [rng.permutation(len(x)) for x in T]; H = [[x[p[h::2]] if len(x) > 1 else x[:0] for x, p in zip(T, P)] for h in (0, 1)]
        for h in (0, 1):
            v = {t: np.zeros(len(s.J)) for t in s.cert}
            for q, (i, j) in enumerate(zip(*s.u)):
                a, b = H[h][i], H[h][j]
                if not (len(a) and len(b)): continue  # fewer than 2 simulated monomers with a place: share 0, the pair is left out
                m = (a[:, None, :] + b[None, :, :]).min(2)
                for t in v: v[t][q] = (m >= t).mean() * f[i] * f[j]
            for t in v: s.R[t, h] = v[t]
        for t in s.cert: s.R[t] = (s.R[t, 0] + s.R[t, 1]) / 2
    def reads(s, t): return np.bincount([p for p, _ in set(s.cert[t])], minlength=len(s.J)).astype(float)
def bal(Y, M, H, w):  # log ratio of the pairs H to the others (-inf or inf without contacts on one side, nan without pairs) and effects of the loci: Newton steps on the Poisson likelihood, loci with weights w (Y, M, H symmetric)
    W = np.outer(w, w); Y, M = Y * W, M * W; k = np.flatnonzero(Y.sum(0) > 0); Y, M, H = (z[np.ix_(k, k)] for z in (Y, M, H)); y, yh = Y.sum(0), (Y * H).sum() / 2; E, h, n = np.log(y / np.sqrt(M.sum())), 0., len(k)
    if not (M * H).sum() or not (M * ~H).sum(): return np.nan, None
    fix = not yh or yh == Y.sum() / 2; h = (30. if yh else -30.) if fix else 0.
    for _ in range(100):
        m = M * np.exp(np.clip(E[:, None] + E[None] + h * H, -40, 40)); A = np.empty((n + 1, n + 1)); A[:n, :n] = m; A[range(n), range(n)] += m.sum(0) + 1e-6; A[n, :n] = A[:n, n] = (m * H).sum(0); A[n, n] = (m * H).sum() / 2 + 1e-9; g = np.append(y - m.sum(0), yh - (m * H).sum() / 2)
        if fix: A[n], A[:, n], A[n, n], g[n] = 0, 0, 1, 0
        d = np.clip(np.linalg.solve(A, g), -2, 2); E += d[:n]; h += d[n]
        if abs(d).max() < 1e-6: break
    out = np.full(len(w), -40.); out[k] = E; return (np.inf * h if fix else h), out
def job(a): return bal(*a)[0]
def sym(s, v): X = np.zeros((s.n, s.n)); X[s.u] = v; return X + X.T
if __name__ == "__main__":
    S = {"PHR": Set(pd, pc, pr), "control": Set(cd, cc, cr)}; ci = lambda v: f"({pct(v, 2.5):.2f} to {pct(v, 97.5):.2f})"; pool = Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 4)))
    for k, s in S.items(): print(f"{k}: {s.n} loci, {len(s.J)} pairs, simulated monomers per locus {s.mono.min()} to {s.mono.max()} (median {np.median(s.mono):.0f}, {(s.mono < 2).sum()} loci with fewer than 2), contacts {s.all}")
    for t in (3, 9):
        print(f"{t} or more extra edits"); Q = {}
        for k, s in S.items():
            use = s.R[t] >= .1; x = s.reads(t) * use; e = s.N * s.R[t] * use; Y, M, H = sym(s, x), sym(s, e), sym(s, s.J > .05) > 0; h, E = bal(Y, M, H, np.ones(s.n)); hi = s.J > .05
            b = np.exp(pool.map(job, [(Y, M, H, np.bincount(rng.integers(0, s.n, s.n), minlength=s.n).astype(float)) for _ in range(20000)], chunksize=20)); Q[k] = np.exp(h), b
            dens = [1000 * x[s.c == c].sum() / max(e[s.c == c].sum(), 1e-9) for c in range(4)]; crude = x[hi].sum() / e[hi].sum() / (x[~hi].sum() / e[~hi].sum())
            print(f"  {k}: certain contacts {len(s.cert[t])} ({100 * len(s.cert[t]) / s.all:.2f}%) in {len(set(r for _, r in s.cert[t]))} reads, pairs {use.sum()} with a median share recognized of {np.median(s.R[t][use]):.2f}, {(x > 0).sum()} with a read, {(E > -40).sum()} loci with a read")
            put(t, k, loci=s.n, pairs=len(s.J), pairs_above=int((s.J > .05).sum()), contacts=s.all, certain=len(s.cert[t]), reads=len({r for _, r in s.cert[t]}), draws_without_contact_above=int((b == 0).sum()), draws_without_ratio=int(np.isnan(b).sum()), reads_used=int(x.sum()), pairs_used=int(use.sum()), ratio=np.exp(h), **pc_(b))
            print("    reads per 1,000 pairs of 5 kb bins, by similarity: " + ", ".join(f"{c} {v:.3f} ({int(x[s.c == i].sum())} reads, {(use & (s.c == i)).sum()} pairs)" for i, (c, v) in enumerate(zip(CL, dens))))
            m = np.where(e > 0, e * np.exp(np.clip(E[s.u[0]] + E[s.u[1]] + np.where(hi, h, 0), -40, 40)), 0); od = max(((x - m) ** 2 - m).sum() / max((m ** 2).sum(), 1e-9), 0); e0, e1 = s.N * s.R[t, 0] * use, s.N * s.R[t, 1] * use
            def known(r, B=200):  # ratios fitted on made-up reads with a true ratio r
                lam = e0 * np.exp(np.clip(E[s.u[0]] + E[s.u[1]], -40, 40)) * np.where(hi, r, 1); lam *= x.sum() / lam.sum(); return np.exp(pool.map(job, [(sym(s, rng.poisson(lam * (rng.gamma(1 / od, od, len(lam)) if od > 0 else 1)) * (e1 > 0)), sym(s, e1), H, np.ones(s.n)) for _ in range(B)], chunksize=10))
            sa = known(Q["PHR"][0]) if k == "control" else None; no = known(1.); put(t, k, **{f"unlinked_{a}": v for a, v in dict(median=np.nanmedian(no), **pc_(no)).items()}, overdispersion=od, ratio_without_locus_effects=crude, **({} if sa is None else {f"with_PHR_ratio_{a}": v for a, v in dict(median=np.nanmedian(sa), **pc_(sa)).items()})); print(f"    ratio above 0.05 / up to 0.05: with locus effects {Q[k][0]:.2f} {ci(b)}, without {crude:.2f}, overdispersion {od:.2f}; made-up reads without a link {np.nanmedian(no):.2f} {ci(no)}" + (f", with the ratio of the PHRs {np.nanmedian(sa):.2f} {ci(sa)}" if sa is not None else "") + f"; bootstrap draws without a contact above 0.05 (ratio 0) {(b == 0).sum()}, without a ratio {np.isnan(b).sum()}", flush=True)
        put(t, "both", ratio=Q["PHR"][0] / Q["control"][0], **pc_(Q["PHR"][1] / Q["control"][1]))
        print(f"  ratio PHR / ratio control {Q['PHR'][0] / Q['control'][0]:.2f} {ci(Q['PHR'][1] / Q['control'][1])}")
