#!/usr/bin/env python3
"""One-sided permutation test of B/W (mean contact between communities / mean contact within) on arm-level contact matrices.

Pairs of arms share arms, so pairs are not independent: the communities are permuted over the arms with community sizes fixed, and in
HG002 both haplotype copies of an arm move together. Pairs of the same chromosome are left out. p = (1 + permutations with B/W at most
the observed one) / (1 + permutations). The observed B/W must equal bw_mantel_pairsets.tsv (754-seed partition, pairs 'inter') when the run is listed there.
Also printed: the same test on the mean rank of contact (within minus between), and B/W with its p after removing groups of arms:
the acrocentric short arms with the X and Y arms, and each community with two or more arms in turn (largest p and largest B/W).
usage: bw_community_permutation.py ASSIGNMENTS.tsv BW_MANTEL_PAIRSETS.tsv N_PERM OUT.tsv RUN_DIR... (RUN_DIR/*_contact_matrix.tsv)"""
import glob, os, re, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from scipy.stats import rankdata
SEED = 20261222
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
asg, ref_tsv, nperm, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
a = pd.read_csv(asg, sep="\t"); COM = dict(zip(a.ChromArm, a.Community))
REF = pd.read_csv(ref_tsv, sep="\t").query("statistic == 'BW' and partition == 'freq754' and pairs == 'inter'").set_index("run")
ACRO_XY = lambda x: x in ("chr13_p", "chr14_p", "chr15_p", "chr21_p", "chr22_p") or x.startswith(("chrX", "chrY"))


def test(m, keep, n):
    b = [re.sub(r"_(MATERNAL|PATERNAL|HAP1|HAP2)", "", x) for x in m.index]; k = [i for i, x in enumerate(b) if keep(x)]
    b = [b[i] for i in k]; v = m.values[np.ix_(k, k)]; arms = sorted(set(b)); K = len(arms); ia = np.array([arms.index(x) for x in b]); chrom = np.array([x.rsplit("_", 1)[0] for x in b])
    i, j = np.triu_indices(len(b), 1); s = chrom[i] != chrom[j]; i, j = i[s], j[s]; v = v[i, j]
    p, q = np.triu_indices(K, 1); R, V, N = [(lambda x: (x + x.T)[p, q])(np.bincount(ia[i] * K + ia[j], w, K * K).reshape(K, K)) for w in (rankdata(v), v, np.ones(len(v)))]  # sums per pair of arms
    code = np.unique([COM[x] for x in arms], return_inverse=True)[1]; rng = np.random.default_rng(SEED)
    def stat(c):
        w = (c[..., p] == c[..., q]).astype(float); nw = w @ N; return (w @ R) / nw - (R.sum() - w @ R) / (N.sum() - nw), ((V.sum() - w @ V) / (N.sum() - nw)) / ((w @ V) / nw)
    r0, b0 = stat(code); hr = hb = 0; null = []
    for x in range(0, n, 2000):
        r, bw = stat(np.array([rng.permutation(code) for _ in range(min(2000, n - x))])); hr += (r >= r0 - 1e-9).sum(); hb += (bw <= b0 * (1 + 1e-12)).sum(); null.append(bw)
    lo, hi = np.percentile(np.concatenate(null), [2.5, 97.5]); return dict(arms=K, pairs=len(v), BW=b0, p_BW=(1 + hb) / (1 + n), p_rank=(1 + hr) / (1 + n), null_lo=lo, null_hi=hi)


def one(d):
    run = os.path.basename(d.rstrip("/")); f = glob.glob(f"{d}/*_contact_matrix.tsv")
    if len(f) != 1: raise SystemExit(f"FATAL {d}: {len(f)} matrices")
    m = pd.read_csv(f[0], sep="\t", index_col=0); r = test(m, lambda x: True, nperm)
    if run not in REF.index: log(f"{run}: no reference B/W for this run")
    elif (g := REF.loc[run]) is not None and (not np.isclose(r["BW"], g.BW, rtol=1e-9) or r["pairs"] != g.n_within + g.n_between): raise SystemExit(f"FATAL {run}: B/W {r['BW']} over {r['pairs']} pairs, reference {g.BW}")
    n2 = nperm // 10; x = test(m, lambda z: not ACRO_XY(z), n2); multi = [c for c, k in a.Community.value_counts().items() if k > 1]
    loo = {c: test(m, lambda z: COM[z] != c, n2) for c in multi}; wp = max(loo, key=lambda c: loo[c]["p_BW"]); wb = max(loo, key=lambda c: loo[c]["BW"])
    r.update(run=run, n_perm=nperm, no_acro_XY_arms=x["arms"], no_acro_XY_BW=x["BW"], no_acro_XY_p=x["p_BW"], leave_one_community_max_p=loo[wp]["p_BW"], leave_one_community_max_p_without=wp, leave_one_community_max_BW=loo[wb]["BW"], leave_one_community_max_BW_without=wb)
    return r


if __name__ == "__main__":
    log(f"assignments {asg}, reference {ref_tsv}, {nperm} permutations ({nperm // 10} for the subsets), seed {SEED}, {len(sys.argv) - 5} runs")
    with ProcessPoolExecutor(8) as ex: rows = list(ex.map(one, sys.argv[5:]))
    t = pd.DataFrame(rows); t = t[["run"] + [c for c in t if c != "run"]].sort_values("run"); t.to_csv(out, sep="\t", index=False, float_format="%.6g"); log(f"{t.run.isin(REF.index).sum()} of {len(t)} observed B/W checked against the reference, all equal; wrote {out} ({len(t)} rows)")
