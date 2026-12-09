#!/usr/bin/env python3
"""Exact within/between-community contact test (B/W, Mann-Whitney U one-sided 'greater') recomputed from the arm-level contact
matrices that analyze_hic_communities.py exported (<prefix>_contact_matrix.tsv), for any arm partition.
The global test depends only on that matrix and the partition (code: within_vs_between_test, per-haplotype expansion by base arm),
so no rerun of the contact pipeline is needed. Gate: with the partition the runs used, every value must equal the run's
<prefix>_global_test.tsv (within_mean, between_mean, n_within, n_between, U, p).
usage: bw_from_matrices.py ANALYZE_HIC_COMMUNITIES_PY CURRENT_PARTITION NEW_PARTITION OUT_TSV RUN_DIR..."""
import sys, os, glob, importlib.util, itertools, datetime
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
spec = importlib.util.spec_from_file_location("ahc", sys.argv[1]); ahc = importlib.util.module_from_spec(spec); spec.loader.exec_module(ahc)
cur, new, out, runs = sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]
log(f"script {sys.argv[1]}; current {cur}; new {new}; out {out}; {len(runs)} run dirs")
P = {k: ahc.load_communities_tsv(p)[1] for k, p in (("current", cur), ("freq754", new))}
def test(M, labels, a2c):
    w, b = [], []
    base = lambda a: a.replace("_MATERNAL", "").replace("_PATERNAL", "").replace("_HAP1", "").replace("_HAP2", "")
    for i, j in itertools.combinations(range(len(labels)), 2):
        ci, cj = a2c.get(base(labels[i])), a2c.get(base(labels[j]))
        (w if ci is not None and cj is not None and ci == cj else b).append(M[i, j])
    s, p = mannwhitneyu(w, b, alternative="greater")
    return np.mean(w), np.mean(b), len(w), len(b), s, p
rows = []
for d in runs:
    mf = glob.glob(f"{d}/*_contact_matrix.tsv"); gf = glob.glob(f"{d}/*_global_test.tsv")
    if len(mf) != 1 or len(gf) != 1: raise SystemExit(f"FATAL {d}: {len(mf)} matrices, {len(gf)} global tests")
    df = pd.read_csv(mf[0], sep="\t", index_col=0); labels = list(df.index); M = df.values
    if list(df.columns) != labels: raise SystemExit(f"FATAL {mf[0]} rows != columns")
    g = pd.read_csv(gf[0], sep="\t"); g = g[g.test == "within_vs_between"].iloc[0]
    ref = (g.within_mean, g.between_mean, int(g.n_within), int(g.n_between), g.U_statistic, g.p_value)
    for k, a2c in P.items():
        r = test(M, labels, a2c)
        if k == "current":
            ok = r[2:4] == ref[2:4] and all(np.isclose(x, y, rtol=1e-12, atol=0) for x, y in zip(r[:2] + r[4:], ref[:2] + ref[4:]))
            if not ok: raise SystemExit(f"FATAL gate failed {d}: recomputed {r} vs global_test {ref}")
        rows.append(dict(run=os.path.basename(d), partition=k, within_mean=r[0], between_mean=r[1], BW=r[1] / r[0], n_within=r[2], n_between=r[3], U=r[4], p=r[5]))
        log(f"{os.path.basename(d)} {k}: B/W {r[1] / r[0]:.4f} within {r[0]:.5f} (n {r[2]}) between {r[1]:.5f} (n {r[3]}) U {r[4]} p {r[5]:.3g}" + (" [gate: equals global_test]" if k == "current" else ""))
pd.DataFrame(rows).to_csv(out, sep="\t", index=False); log(f"wrote {out} ({len(rows)} rows)")
