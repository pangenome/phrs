#!/usr/bin/env python3
"""B/W contact ratio and arm-level Mantel rho on named arm-pair sets, from the arm-level contact matrices of the final PHR set.

Problem: the published B/W (bw_from_matrices.py) uses every pair of the haplotype-resolved arm matrix, so it includes pairs of the
same chromosome (an arm with itself on the other haplotype, p with q of one chromosome), and the paper describes it as
inter-chromosomal. The published Mantel values come from two pair sets (analyze_hic_communities.py: all pairs of the
haplotype-collapsed matrix; contact_controls_r3m3.py --inter: pairs of arms on different chromosomes, arms without contact dropped).

For each run directory (<prefix>_contact_matrix.tsv + <prefix>_global_test.tsv):
  B/W   between mean / within mean, Mann-Whitney U one-sided 'greater' (within > between), as within_vs_between_test.
        pair sets: all (published), inter (drops pairs whose two arms are on the same chromosome).
        Gates: 'all' with the run's partition equals <prefix>_global_test.tsv; 'all' with the 754-seed partition equals BW_REF_TSV.
  Mantel Spearman rho(1 - arm distance, contact), contact collapsed to arms by the mean over all haplotype combinations
        (analyze_hic_communities.py), p from N_PERM permutations of the arm labels (rows and columns together).
        pair sets: all (gate: equals the run's global_test mantel rho), inter (all arms), inter_contact (inter, arms whose
        row sum without the diagonal is > 0 after symmetrization, the arm set of contact_controls_r3m3.py --inter).
usage: bw_mantel_pairsets.py ANALYZE_HIC_COMMUNITIES_PY RUN_PARTITION FREQ754_PARTITION BW_REF_TSV ARM_DIST N_PERM OUT_TSV RUN_DIR...
"""
import sys, os, glob, importlib.util, itertools, datetime
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, rankdata

log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
ahc_py, cur, new, bwref, distf, nperm, out, runs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], int(sys.argv[6]), sys.argv[7], sys.argv[8:]
log(f"analyze_hic_communities {ahc_py}; run partition {cur}; 754-seed partition {new}; B/W reference {bwref}; arm distances {distf}; {nperm} permutations; out {out}; {len(runs)} run dirs")
spec = importlib.util.spec_from_file_location("ahc", ahc_py); ahc = importlib.util.module_from_spec(spec); spec.loader.exec_module(ahc)
P = {k: ahc.load_communities_tsv(p)[1] for k, p in (("run", cur), ("freq754", new))}
for k, v in P.items(): log(f"partition {k}: {len(v)} arms, {len(set(v.values()))} communities")
REF = pd.read_csv(bwref, sep="\t").set_index(["run", "partition"])
D, dl = ahc.load_arm_dist_matrix(distf); S = 1.0 - D; di = {a: i for i, a in enumerate(dl)}
log(f"arm distance matrix: {len(dl)} arms")
base = lambda a: a.replace("_MATERNAL", "").replace("_PATERNAL", "").replace("_HAP1", "").replace("_HAP2", "")
chrom = lambda a: base(a).rsplit("_", 1)[0]


def bw(M, labels, a2c, inter):
    w, b, ns = [], [], 0
    for i, j in itertools.combinations(range(len(labels)), 2):
        if inter and chrom(labels[i]) == chrom(labels[j]): ns += 1; continue
        ci, cj = a2c.get(base(labels[i])), a2c.get(base(labels[j]))
        (w if ci is not None and cj is not None and ci == cj else b).append(M[i, j])
    u, p = mannwhitneyu(w, b, alternative="greater")
    return dict(within_mean=np.mean(w), between_mean=np.mean(b), BW=np.mean(b) / np.mean(w), n_within=len(w), n_between=len(b), n_dropped_same_chrom=ns, U=u, p=p)


def collapse(M, labels):  # analyze_hic_communities.py Step 6: mean over every haplotype combination
    u = list(dict.fromkeys(base(a) for a in labels)); ui = {a: i for i, a in enumerate(u)}
    A = np.zeros((len(u), len(u))); N = np.zeros((len(u), len(u)))
    for i, x in enumerate(labels):
        for j, y in enumerate(labels): A[ui[base(x)], ui[base(y)]] += M[i, j]; N[ui[base(x)], ui[base(y)]] += 1
    return A / np.maximum(N, 1), u


def mantel(C, arms, sel, rng):
    I, J = [np.array(x, dtype=int) for x in zip(*[(i, j) for i, j in itertools.combinations(range(len(arms)), 2) if sel(arms[i], arms[j])])]
    s = S[np.ix_([di[a] for a in arms], [di[a] for a in arms])]; c = C[I, J]
    rho = spearmanr(s[I, J], c)[0]; rc = rankdata(c)
    null = np.array([np.corrcoef(rankdata(s[np.ix_(p, p)][I, J]), rc)[0, 1] for p in (rng.permutation(len(arms)) for _ in range(nperm))])
    return dict(n_arms=len(arms), n_pairs=len(I), rho=rho, p_perm=(1 + (null >= rho).sum()) / (1 + nperm))


rows = []
for d in runs:
    run = os.path.basename(d.rstrip("/"))
    mf, gf = glob.glob(f"{d}/*_contact_matrix.tsv"), glob.glob(f"{d}/*_global_test.tsv")
    if len(mf) != 1 or len(gf) != 1: raise SystemExit(f"FATAL {d}: {len(mf)} matrices, {len(gf)} global tests")
    df = pd.read_csv(mf[0], sep="\t", index_col=0); labels = list(df.index); M = df.values
    if list(df.columns) != labels: raise SystemExit(f"FATAL {mf[0]}: rows != columns")
    g = pd.read_csv(gf[0], sep="\t").set_index("test")
    log(f"{run}: {mf[0]} {len(labels)} haplotype arms, {len(labels) * (len(labels) - 1) // 2} pairs")
    for k, a2c in P.items():
        for inter in (False, True):
            r = bw(M, labels, a2c, inter)
            if not inter:
                ref = g.loc["within_vs_between"] if k == "run" else REF.loc[(run, "freq754")].rename({"U": "U_statistic", "p": "p_value"})
                got = (r["within_mean"], r["between_mean"], r["U"], r["p"]); exp = (ref.within_mean, ref.between_mean, ref.U_statistic, ref.p_value)
                if (r["n_within"], r["n_between"]) != (int(ref.n_within), int(ref.n_between)) or not np.allclose(got, exp, rtol=1e-12, atol=0):
                    raise SystemExit(f"FATAL regression {run} {k}: {r} vs {dict(ref)}")
                log(f"{run} {k} B/W all pairs: regression passed ({'global_test' if k == 'run' else bwref})")
            rows.append(dict(run=run, statistic="BW", partition=k, pairs="inter" if inter else "all", **r))
            log(f"{run} {k} B/W {'inter' if inter else 'all'}: {r['BW']:.4f} (within {r['within_mean']:.5f} n {r['n_within']}, between {r['between_mean']:.5f} n {r['n_between']}, "
                f"same-chromosome pairs dropped {r['n_dropped_same_chrom']}) U {r['U']} p {r['p']:.3g}")
    C, arms = collapse(M, labels); arms_d = [a for a in arms if a in di]
    log(f"{run}: collapsed to {len(arms)} arms; {len(arms_d)} in the distance matrix; dropped (not in distance matrix) {sorted(set(arms) - set(arms_d))}")
    k = [arms.index(a) for a in arms_d]; C = C[np.ix_(k, k)]; Cs = (C + C.T) / 2
    z = [a for a, r in zip(arms_d, Cs.sum(1) - np.diag(Cs)) if r <= 0]
    log(f"{run}: arms without contact to any other arm (dropped in inter_contact): {z}")
    for name, sel, keep in (("all", lambda x, y: True, arms_d), ("inter", lambda x, y: chrom(x) != chrom(y), arms_d),
                            ("inter_contact", lambda x, y: chrom(x) != chrom(y), [a for a in arms_d if a not in z])):
        kk = [arms_d.index(a) for a in keep]
        r = mantel(C[np.ix_(kk, kk)], keep, sel, np.random.default_rng(20261217))
        if name == "all":
            ref = g.loc["mantel", "U_statistic"]
            if not np.isclose(r["rho"], ref, rtol=1e-10, atol=0): raise SystemExit(f"FATAL regression {run} Mantel all: {r['rho']} vs {ref}")
            log(f"{run} Mantel all pairs: regression passed (global_test rho {ref})")
        rows.append(dict(run=run, statistic="mantel", partition="NA", pairs=name, **r))
        log(f"{run} Mantel {name}: rho {r['rho']:.4f} arms {r['n_arms']} pairs {r['n_pairs']} p {r['p_perm']:.2g}")
pd.DataFrame(rows).to_csv(out, sep="\t", index=False); log(f"wrote {out} ({len(rows)} rows)")
