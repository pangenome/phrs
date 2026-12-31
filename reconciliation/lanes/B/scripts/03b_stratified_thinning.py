#!/usr/bin/env python3
"""Lane B: arm-pair-stratified thinning null.

For every exact-window filter step (and pub_bins_to_exact transition), preserve the actual
retained contact count per arm pair and draw which contacts are retained uniformly within each
arm pair from the pre-filter universe. Also computes rho of the deterministic retention-profile
matrix (universe arm-pair weight scaled by the actual per-arm-pair retention fraction).
This tests whether the change in Mantel rho is explained by the arm-pair retention profile alone
(which is where similarity acts) or also by within-arm-pair contact-weight selection.

Output: tables/thinning_stratified.tsv
"""
import csv, os, sys, zlib
import numpy as np
from scipy.stats import spearmanr, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from laneB_lib import GenomeData

OUTDIR = "/home/erikg/phrs/reconciliation/lanes/B/tables"
GENOMES = ("CHM13", "HG002")
ARMSETS = (0, 3)
NREP = 1000
SEED = 20261234


def fast_rho(sim_z, c):
    if np.std(c) == 0:
        return np.nan
    rc = rankdata(c)
    rc = (rc - rc.mean()) / rc.std()
    return float((sim_z * rc).mean())


def main():
    rows = []
    for gi, G in enumerate(GENOMES):
        d = GenomeData(G, 50000)
        for armset in ARMSETS:
            A = d.arm_setup(armset)
            nA = A["nA"]
            npairs = len(A["pairs"])
            s = A["sim_pairs"]
            rs = rankdata(s); sim_z = (rs - rs.mean()) / rs.std()
            # code -> pair index mapping
            pair_idx = {}
            for t, (i, j) in enumerate(A["pairs"]):
                pair_idx[(min(i, j), max(i, j))] = t
            def setup_universe(mask_u):
                idx = np.nonzero(mask_u & A["karm"] & d.wfin)[0]
                codes = np.array([min(A["a1"][k], A["a2"][k]) * nA + max(A["a1"][k], A["a2"][k])
                                  for k in idx], int)
                # map code to pair t
                t_arr = np.array([pair_idx.get((c // nA, c % nA), -1) for c in codes], int)
                keep = t_arr >= 0
                return idx[keep], codes[keep], t_arr[keep]
            def run_step(step, univ_mask, fmask):
                idx_u, codes_u, t_u = setup_universe(univ_mask)
                val_u = A["val"][idx_u]
                sel = (fmask & univ_mask & A["karm"] & d.wfin)
                # count per code in universe and actual retained
                # map selected indices to codes via dict from pair index? easier use code for all selected karm
                idx_s = np.nonzero(sel)[0]
                codes_s = np.array([min(A["a1"][k], A["a2"][k]) * nA + max(A["a1"][k], A["a2"][k])
                                    for k in idx_s], int)
                t_s = np.array([pair_idx.get((c // nA, c % nA), -1) for c in codes_s], int)
                ok = t_s >= 0
                idx_s, codes_s, t_s = idx_s[ok], codes_s[ok], t_s[ok]
                # actual matrix vector
                c_act = np.zeros(npairs)
                if len(idx_s):
                    np.add.at(c_act, t_s, A["val"][idx_s])
                rho_actual = fast_rho(sim_z, c_act)
                if len(idx_u) == 0:
                    return None
                # code list and counts
                uc, inv = np.unique(codes_u, return_inverse=True)
                n_u = np.bincount(inv)
                # map codes to pair t for universe
                ut = np.array([pair_idx.get((int(c) // nA, int(c) % nA), -1) for c in uc], int)
                # actual retained counts per code
                n_r = np.zeros(len(uc), int)
                w_u = np.zeros(len(uc)); w_r = np.zeros(len(uc))
                if len(idx_s):
                    # map selected codes to uc index
                    pos = {int(c): t for t, c in enumerate(uc)}
                    for k, c, t in zip(idx_s, codes_s, t_s):
                        if int(c) in pos:
                            n_r[pos[int(c)]] += 1
                            w_r[pos[int(c)]] += A["val"][k]
                w_u = np.bincount(inv, weights=val_u)
                # profile expected matrix
                c_prof = np.zeros(npairs)
                frac = n_r / np.maximum(n_u, 1)
                for t, c in enumerate(uc):
                    if ut[t] >= 0:
                        c_prof[ut[t]] += w_u[t] * frac[t]
                rho_prof = fast_rho(sim_z, c_prof)
                if len(idx_s) == len(idx_u):
                    rows.append([G, 50000, armset, step, int(len(idx_s)), int(len(idx_u)),
                                 int((n_u > 0).sum()), rho_actual, rho_prof, 0,
                                 np.nan, np.nan, np.nan, np.nan, np.nan, np.nan])
                    return None
                # stratified null
                rng = np.random.default_rng(SEED + 1000 * gi + 100 * armset +
                                            (zlib.crc32(step.encode()) % 997))
                reps = np.empty(NREP)
                N = len(idx_u)
                for rep in range(NREP):
                    r = rng.random(N)
                    order = np.lexsort((r, inv))
                    # rank within group
                    cnts = n_u
                    starts = np.r_[0, np.cumsum(cnts)[:-1]]
                    grp_sorted = inv[order]
                    rank = np.arange(N) - starts[grp_sorted]
                    pick_mask = rank < n_r[grp_sorted]
                    sel_u = order[pick_mask]
                    # selected contacts per code
                    csel = np.zeros(npairs)
                    tt = t_u[sel_u]
                    np.add.at(csel, tt, val_u[sel_u])
                    reps[rep] = fast_rho(sim_z, csel)
                fin = reps[np.isfinite(reps)]
                mean, sd = float(fin.mean()), float(fin.std(ddof=1))
                return [G, 50000, armset, step, int(len(idx_s)), int(len(idx_u)),
                        int((n_u > 0).sum()), rho_actual, rho_prof, NREP, mean, sd,
                        float(np.percentile(fin, 2.5)), float(np.percentile(fin, 97.5)),
                        float(np.mean(fin >= rho_actual)),
                        float((rho_actual - mean) / sd) if sd > 0 else np.nan]
            univ_pub = A["karm"] & d.wfin
            univ_ex = d.m_in & univ_pub
            step_dict = dict(d.steps_all)
            for name, mask in d.steps_all:
                if name.startswith("ex_"):
                    r = run_step(name, univ_ex, mask)
                    if r is not None:
                        rows.append(r)
            r = run_step("pub_bins_to_exact", univ_pub, step_dict["ex_all"])
            if r is not None:
                rows.append(r)
            print(f"# {G} a{armset} done", flush=True)
    with open(f"{OUTDIR}/thinning_stratified.tsv", "w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["genome", "res", "armset", "step", "n_retained", "n_universe",
                    "n_arm_pairs_with_universe_contacts", "rho_actual", "rho_profile_expected",
                    "null_nrep", "rho_strat_null_mean", "rho_strat_null_sd",
                    "rho_strat_null_q025", "rho_strat_null_q975", "frac_strat_null_ge_actual",
                    "z_actual_vs_strat_null"])
        for r in rows:
            w.writerow([f"{x:.6g}" if isinstance(x, float) and np.isfinite(x) else ("nan" if isinstance(x, float) else x)
                        for x in r])
    print("wrote thinning_stratified.tsv")


if __name__ == "__main__":
    main()
