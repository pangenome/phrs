#!/usr/bin/env python3
"""Clean-arm robustness: partial-PHR arms, leave-one-arm-out, independent thinning check of real vs simulation,
and arm-permutation p for the residual Mantel after artifact subtraction."""
import collections, csv, gzip, itertools, os
import numpy as np
from scipy.stats import spearmanr

REPO = "/home/erikg/phrs"; SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
FB = f"{SIM}/flank_bridge"; OUT = f"{REPO}/reconciliation/lanes/C/tables"
DIST = f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
rowsd = list(csv.reader(open(DIST), delimiter="\t")); cols = [c for c in rowsd[0] if c]
D = {(x[0], c): float(v) for x in rowsd[1:] for c, v in zip(cols, x[1:])}
chrom = lambda a: a.rsplit("_", 1)[0]
armrows = list(csv.DictReader(open(f"{OUT}/armpair_real_vs_sim.tsv"), delimiter="\t"))

def mat_for(g, armset, keep_arms=None):
    sub = [r for r in armrows if r["genome"] == g and r["armset"] == str(armset)]
    if keep_arms is not None:
        sub = [r for r in sub if r["arm_a"] in keep_arms and r["arm_b"] in keep_arms]
    return sub

def rho_from(sub, col):
    s = np.array([float(r["Similarity"]) for r in sub])
    w = np.array([float(r[col]) for r in sub])
    return spearmanr(s, w)[0] if len(sub) > 2 and np.std(w) > 0 else np.nan

# partial PHR arms from armsets_phrflank
partial = collections.defaultdict(dict); excluded = collections.defaultdict(set)
for x in csv.DictReader(open(f"{FB}/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1": excluded[x["genome"]].add(x["arm"])
    elif float(x["cov_pct"]) > 0: partial[x["genome"]][x["arm"]] = float(x["cov_pct"])

out = []
for g in ("CHM13", "HG002"):
    sub = mat_for(g, 3)
    all_arms = sorted({r["arm_a"] for r in sub} | {r["arm_b"] for r in sub})
    clean_no_partial = [a for a in all_arms if a not in partial[g]]
    out.append(dict(genome=g, analysis="clean_arms_all", n_arms=len(all_arms),
                    real_rho=rho_from(sub, "real_weighted"), sim_rho=rho_from(sub, "sim_weighted_mean"),
                    partial_pct=sum(1 for r in sub if r["arm_a"] in partial[g] or r["arm_b"] in partial[g]),
                    partial_arms=",".join(sorted(partial[g])),
                    partial_cov_pct=",".join(f"{a}:{partial[g][a]:g}" for a in sorted(partial[g]))))
    sub2 = mat_for(g, 3, set(clean_no_partial))
    out.append(dict(genome=g, analysis="clean_arms_no_partial_PHR", n_arms=len(clean_no_partial),
                    real_rho=rho_from(sub2, "real_weighted"), sim_rho=rho_from(sub2, "sim_weighted_mean"),
                    partial_pct=0, partial_arms="", partial_cov_pct=""))
    # leave-one-arm-out
    loo = []
    for a in all_arms:
        keep = [x for x in all_arms if x != a]
        s2 = mat_for(g, 3, set(keep))
        loo.append((a, rho_from(s2, "real_weighted"), rho_from(s2, "sim_weighted_mean")))
    vals = np.array([x[1] for x in loo], float)
    worst = min(loo, key=lambda x: x[1] if np.isfinite(x[1]) else 9)
    best = max(loo, key=lambda x: x[1] if np.isfinite(x[1]) else -9)
    out.append(dict(genome=g, analysis="clean_arms_leave_one_arm_out", n_arms=len(all_arms),
                    real_rho=float(np.nanmean(vals)), sim_rho=float(np.nanmean([x[2] for x in loo])),
                    partial_pct=int(np.isfinite(vals).sum()),
                    partial_arms=f"min={worst[0]}:{worst[1]:.4f};max={best[0]}:{best[1]:.4f}", partial_cov_pct=""))

with open(f"{OUT}/cleanarm_sensitivity.tsv", "w") as o:
    H = list(out[0].keys()); o.write("\t".join(H) + "\n")
    for r in out: o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# independent thinning check: real exact-window clean-arm pair-level weights
def real_pair_values(g, armset):
    r = 50000
    size = collections.Counter()
    Wt = {}
    for l in gzip.open(f"{FB}/data_fb/{g}_50000_bins.tsv.gz", "rt"):
        f = l.rstrip("\n").split("\t")
        if f[0] == "chrom": continue
        Wt[(f[0], int(f[1]))] = float(f[3]) if f[3] not in ("", "nan", "NaN") else np.nan
        size[f[0]] = max(size[f[0]], int(f[1]) + r)
    W = list(csv.DictReader(open(f"{FB}/data_fb/{g}.windows.tsv"), delimiter="\t"))
    flank = {}
    for w in W:
        e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
        lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, size[c]))
        bs = {(c, s) for s in range((lo // r) * r, ((hi - 1) // r + 1) * r, r) if (c, s) in Wt}
        flank[w["end"]] = (c, lo, hi, bs)
    labels = [w["end"] for w in W]
    arm = lambda a: a.replace("_MATERNAL", "").replace("_PATERNAL", "")
    A = sorted({arm(a) for a in labels if arm(a) not in excluded[g] and arm(a) in {x[0] for x in D}})
    if armset == 0: A = sorted({arm(a) for a in labels if arm(a) in {x[0] for x in D}})
    ai = {a: i for i, a in enumerate(A)}
    combos = np.zeros((len(A), len(A)), int)
    for i, a in enumerate(labels):
        for j, b in enumerate(labels):
            if i != j and arm(a) in ai and arm(b) in ai: combos[ai[arm(a)], ai[arm(b)]] += 1
    sz = {w["end"]: flank[w["end"]][2] - flank[w["end"]][1] for w in W}
    a1, a2, val = [], [], []
    for l in gzip.open(f"{FB}/step3/pairs_flank_{g}.v3.tsv.gz", "rt"):
        f = l.rstrip("\n").split("\t")
        rd_, e1, c1, p1, e2, c2, p2, mq1, mq2 = f
        b1 = (c1, ((int(p1) - 1) // r) * r); b2 = (c2, ((int(p2) - 1) // r) * r)
        if e1 not in flank or e2 not in flank: continue
        if b1 not in flank[e1][3] or b2 not in flank[e2][3]: continue
        if not (flank[e1][1] <= int(p1) < flank[e1][2] and flank[e2][1] <= int(p2) < flank[e2][2]): continue
        i, j = ai.get(arm(e1)), ai.get(arm(e2))
        if i is None or j is None or chrom(arm(e1)) == chrom(arm(e2)): continue
        w1, w2 = Wt[b1], Wt[b2]
        if np.isnan(w1) or np.isnan(w2): continue
        a1.append(i); a2.append(j); val.append(w1 * w2 / (sz[e1] + sz[e2]) / max(combos[i, j], 1))
    pairs = [(i, j) for i, j in itertools.combinations(range(len(A)), 2)
             if chrom(A[i]) != chrom(A[j]) and (A[i], A[j]) in D]
    II = np.array([i for i, j in pairs]); JJ = np.array([j for i, j in pairs])
    sim = np.array([1.0 - D[(A[i], A[j])] for i, j in pairs])
    return np.array(a1), np.array(a2), np.array(val), II, JJ, sim

def thin_check(g, armset, simcounts, nrep=500):
    a1, a2, val, II, JJ, sim = real_pair_values(g, armset)
    rng = np.random.default_rng(20261231)
    rows = []
    for n in simcounts:
        reps = np.empty(nrep)
        for t in range(nrep):
            idx = rng.choice(len(val), min(n, len(val)), replace=False)
            M = np.zeros((len(sim), len(sim)))  # will be wrong shape; build arm matrix
            M = np.zeros((max(max(a1), max(a2)) + 1, max(max(a1), max(a2)) + 1))
            np.add.at(M, (a1[idx], a2[idx]), val[idx]); np.add.at(M, (a2[idx], a1[idx]), val[idx])
            reps[t] = spearmanr(sim, M[II, JJ])[0]
        rows.append((g, armset, n, reps.mean(), reps.std(ddof=1), np.percentile(reps, 2.5), np.percentile(reps, 97.5), len(val)))
    return rows

# compare stored thin13 (per-seed) with our thinning at the same n
stored_thin = []
for g in ("CHM13", "HG002"):
    for r in csv.DictReader(open(f"{FB}/point2/thin13_{g}_a3.tsv"), delimiter="\t"):
        stored_thin.append((g, int(r["n_sim_pairs"]), float(r["rho_sim"]), float(r["real_thin_mean"]), float(r["real_thin_sd"]),
                            float(r["share_draws_le_sim"]), float(r["rho_real_full"])))
outrows = []
for g in ("CHM13", "HG002"):
    counts = sorted({x[1] for x in stored_thin if x[0] == g})
    rows = thin_check(g, 3, counts, nrep=500)
    for (g2, armset, n, m, sd, lo, hi, nreal), (_, n2, rsim, smean, ssd, sshare, rfull) in zip(rows, [x for x in stored_thin if x[0] == g and x[1] in counts][:len(rows)]):
        outrows.append(dict(genome=g, armset=3, n=n, thin_mean=m, thin_sd=sd, thin_q025=lo, thin_q975=hi,
                            stored_thin_mean=smean, stored_thin_sd=ssd, n_real_pairs=nreal))
with open(f"{OUT}/thinning_recheck.tsv", "w") as o:
    H = list(outrows[0].keys()); o.write("\t".join(H) + "\n")
    for r in outrows: o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# arm permutation p for residual Mantel after scaling artifact to real total weight
res_rows = []
for g in ("CHM13", "HG002"):
    for armset in (0, 3):
        sub = mat_for(g, armset)
        arms = sorted({r["arm_a"] for r in sub} | {r["arm_b"] for r in sub})
        ai = {a: i for i, a in enumerate(arms)}; nA = len(arms)
        R = np.zeros((nA, nA)); A = np.zeros((nA, nA)); S = np.zeros((nA, nA))
        for r in sub:
            i, j = ai[r["arm_a"]], ai[r["arm_b"]]
            R[i, j] = R[j, i] = float(r["real_weighted"])
            A[i, j] = A[j, i] = float(r["sim_weighted_mean"])
            s = float(r["Similarity"]); S[i, j] = S[j, i] = s
        alpha = R.sum() / A.sum()
        E = R - alpha * A
        pairs = [(i, j) for i in range(nA) for j in range(i + 1, nA) if chrom(arms[i]) != chrom(arms[j])]
        ii = np.array([p[0] for p in pairs]); jj = np.array([p[1] for p in pairs])
        rho = spearmanr(S[ii, jj], E[ii, jj])[0]
        rng = np.random.default_rng(20261231); N = 10000; nul = np.empty(N)
        for t in range(N):
            perm = rng.permutation(nA)
            nul[t] = spearmanr(S[np.ix_(perm, perm)][ii, jj], E[ii, jj])[0]
        p = (1 + (nul >= rho).sum()) / (1 + N)
        res_rows.append(dict(genome=g, armset=armset, residual_rho=rho, p_arm_perm=p, alpha=alpha))
with open(f"{OUT}/residual_permutation.tsv", "w") as o:
    H = list(res_rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in res_rows: o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

print(open(f"{OUT}/cleanarm_sensitivity.tsv").read())
print(open(f"{OUT}/residual_permutation.tsv").read())
print("thin recheck rows", len(outrows))
print(open(f"{OUT}/thinning_recheck.tsv").read()[:1500])
