#!/usr/bin/env python3
"""Block order and block repertoire of arm pairs, within against between communities, with the communities permuted over the arms (community sizes
fixed), because pairs of arms share arms and are not independent. Statistic: mean rank within minus mean rank between communities, over all pairs
(all) and with ranks centred within pairs that share the same number of partner arms (same_n_partners). Two-sided p: permutations whose distance
from the permutation mean is at least that of the observed value, (1 + count) / (1 + permutations); one-sided p and twice the one-sided p beside it.
usage: arm_module_arm_permutation.py ORDER_TSV ASSIGNMENTS_TSV N_PERM SEED PROCESSES > OUT_TSV"""
import csv, sys, time
from multiprocessing import Pool
import numpy as np
from scipy.stats import rankdata
order, assign, nperm, seed, procs = sys.argv[1], sys.argv[2], *map(int, sys.argv[3:6]); CH = 20000
log = lambda m: print(f"{time.strftime('%Y-%m-%d %H:%M:%S %Z')} {m}", file=sys.stderr, flush=True)
R = list(csv.DictReader(open(order), delimiter="\t")); com = {r["ChromArm"]: r["Community"] for r in csv.DictReader(open(assign), delimiter="\t")}
A = sorted({r[c] for r in R for c in ("arm1", "arm2")}); ix = {a: i for i, a in enumerate(A)}; code = np.unique([com[a] for a in A], return_inverse=True)[1]
I, J = (np.array([ix[r[c]] for r in R]) for c in ("arm1", "arm2")); same = code[I] == code[J]; k = np.array([r["n_shared_partners"] for r in R])
if (same != np.array([r["community_relation"] == "same" for r in R])).any(): sys.exit("FATAL the communities of ASSIGNMENTS_TSV do not give the community_relation of ORDER_TSV")
K = [("order_rho", "all"), ("order_rho", "same_n_partners"), ("repertoire_jaccard", "all"), ("repertoire_jaccard", "same_n_partners")]; V = []
for col, w in K:
    v = rankdata([float(r[col]) for r in R])
    if w != "all":
        for x in np.unique(k): v[k == x] -= v[k == x].mean()
    V.append(v)
V = np.array(V).T; tot = V.sum(0); n = len(R)
def stat(S): m = S.sum(1, keepdims=True); w = S @ V; return w / m - (tot - w) / (n - m)
def chunk(ss): g = np.random.default_rng(ss); c = code[g.random((CH, len(A))).argsort(1)]; return stat((c[:, I] == c[:, J]).astype(float))
if __name__ == "__main__":
    log(f"{order}: {n} pairs, {same.sum()} within, {len(A)} arms, {code.max() + 1} communities; {nperm} permutations, seed {seed}")
    with Pool(procs) as p: T = np.vstack(p.map(chunk, np.random.SeedSequence(seed).spawn(nperm // CH), chunksize=1))
    o = stat(same[None].astype(float))[0]; N = len(T); m = T.mean(0); e = 1e-9
    print("measure\tpairs_compared\tn_arms\tn_pairs\tn_within\tn_perm\tobserved\tpermutation_mean\tp_one_sided\tp_two_sided\tp_twice_one_sided")
    for q, (c, w) in enumerate(K):
        p1 = (1 + (T[:, q] >= o[q] - e).sum()) / (N + 1); p2 = (1 + (abs(T[:, q] - m[q]) >= abs(o[q] - m[q]) - e).sum()) / (N + 1)
        print(c, w, len(A), n, same.sum(), N, f"{o[q]:.4f}", f"{m[q]:.4f}", f"{p1:.3g}", f"{p2:.3g}", f"{2 * p1:.3g}", sep="\t")
    log("done")
