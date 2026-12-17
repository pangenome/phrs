#!/usr/bin/env python3
"""Bootstrap of the arm-level Jaccard matrix of the paper (reviewer point D-M9), on the final PHR set.
The paper's arm distance (detect_communities.R --level arm) is the mean of 1 - odgi Jaccard similarity over all ordered
PHR pairs (i in arm A, j in arm B, self pairs included). One replicate resamples the PHRs of every arm with replacement
(arm sizes kept) and recomputes that mean; with multiplicities w it is sum_ij w_i w_j d_ij / (n_A n_B), exactly the mean of
the submatrix of the resampled indices. Replicate 0 is the observed matrix and must equal the paper's arm.dist_matrix.tsv.
usage: jaccard_boot_matrices.py SIM_TSV_GZ FAI PAPER_ARM_DIST_TSV N_REPS OUT_TSV_GZ"""
import gzip, re, sys, time
import numpy as np, pandas as pd
sim, fai, ref, nrep, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
log = lambda m: print(time.strftime("%Y-%m-%d %H:%M:%S"), m, flush=True)
log(f"sim {sim}, fai {fai}, reference {ref}, replicates {nrep}, out {out}, seed 20260518")
names = [l.split("\t")[0] for l in open(fai)]; N = len(names); idx = {n: k for k, n in enumerate(names)}
arm_of = []
for n in names:
    m = re.search(r"_(chr[0-9XY]+)_([pq])arm$", n)
    if not m: sys.exit(f"FATAL no arm in {n}")
    arm_of.append(f"{m.group(1)}_{m.group(2)}")
log(f"{N} sequences in the FASTA index")
D = np.full((N, N), np.nan); seen = 0
for ch in pd.read_csv(sim, sep="\t", usecols=["group.a", "group.b", "jaccard.similarity"], chunksize=20_000_000,
                      dtype={"group.a": str, "group.b": str, "jaccard.similarity": np.float64}):
    a = ch["group.a"].map(idx); b = ch["group.b"].map(idx)
    if a.isna().any() or b.isna().any(): sys.exit("FATAL similarity names not in the FASTA index")
    D[a.to_numpy(int), b.to_numpy(int)] = 1.0 - ch["jaccard.similarity"].to_numpy(); seen += len(ch)
    log(f"  read {seen:,} rows")
if seen != N * N or np.isnan(D).any(): sys.exit(f"FATAL {seen} rows for {N*N} ordered pairs, {int(np.isnan(D).sum())} cells empty")
log(f"all {N*N:,} ordered pairs filled; max |d_ij - d_ji| {np.abs(D - D.T).max():.3g}; diagonal max {np.diag(D).max():.3g}")
r = pd.read_csv(ref, sep="\t", index_col=0); arms = list(r.index)
if sorted(arms) != sorted(set(arm_of)): sys.exit(f"FATAL arm sets differ: {sorted(set(arms) ^ set(arm_of))}")
ai = np.array([arms.index(a) for a in arm_of]); members = [np.where(ai == k)[0] for k in range(len(arms))]
nA = np.array([len(m) for m in members], float)
log("PHRs per arm: " + ", ".join(f"{a} {int(n)}" for a, n in zip(arms, nA)))
rng = np.random.default_rng(20260518); iu = np.triu_indices(len(arms))
def armmat(w):
    M = np.zeros((N, len(arms))); M[np.arange(N), ai] = w
    return (M.T @ (D @ M)) / np.outer(nA, nA)
obs = armmat(np.ones(N)); dev = np.abs(obs - r.loc[arms, arms].to_numpy()).max()
log(f"replicate 0 (observed) vs the paper's arm matrix: max |difference| {dev:.3g}")
if dev > 1e-9: sys.exit("FATAL observed arm matrix differs from the paper's")
with gzip.open(out, "wt") as f:
    f.write("rep\t" + "\t".join(f"{arms[i]}|{arms[j]}" for i, j in zip(*iu)) + "\n")
    f.write("0\t" + "\t".join(f"{v:.8g}" for v in obs[iu]) + "\n")
    for rep in range(1, nrep + 1):
        w = np.zeros(N)
        for m in members: w += np.bincount(rng.choice(m, len(m)), minlength=N)
        f.write(f"{rep}\t" + "\t".join(f"{v:.8g}" for v in armmat(w)[iu]) + "\n")
        if rep % 100 == 0: log(f"  replicate {rep}")
log(f"wrote {out}")
