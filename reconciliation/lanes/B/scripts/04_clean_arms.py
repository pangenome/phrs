#!/usr/bin/env python3
"""Lane B: clean-arm exclusion (arms whose 100 kb flank is 100% PHR in the 5 Mb call).

Compares the clean-arm exact-window Mantel rho with
  (a) random subsets of the same number of arms from the all-arm exact-window matrix,
  (b) random contact thinning of the all-arm exact-window universe at the clean-arm contact count,
  (c) leave-one-arm-out contributions.
Also summarises the contact/similarity composition of the excluded arms.
Outputs tables/clean_arm_exclusion.tsv, tables/clean_arm_leave_one_out.tsv,
tables/clean_arm_composition.tsv.
"""
import csv, os, sys
import numpy as np
from scipy.stats import spearmanr, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from laneB_lib import GenomeData

OUTDIR = "/home/erikg/phrs/reconciliation/lanes/B/tables"
GENOMES = ("CHM13", "HG002")
NREP = 5000
SEED = 20261233


def fast_rho_xy(s, c):
    if len(s) < 3 or np.std(s) == 0 or np.std(c) == 0:
        return np.nan
    rs = rankdata(s); rs = (rs - rs.mean()) / rs.std()
    rc = rankdata(c); rc = (rc - rc.mean()) / rc.std()
    return float((rs * rc).mean())


def write_tsv(path, header, rows):
    with open(path, "w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        for r in rows:
            w.writerow([f"{x:.6g}" if isinstance(x, float) and np.isfinite(x) else ("nan" if isinstance(x, float) else x)
                        for x in r])


def main():
    out = []
    loo_rows = []
    comp_rows = []
    for gi, G in enumerate(GENOMES):
        d = GenomeData(G, 50000)
        A0 = d.arm_setup(0)
        A3 = d.arm_setup(3)
        univ = d.m_in & A0["karm"] & d.wfin
        M_all = d.make_matrix(A0, univ)
        # exact clean: mask in A0 indices where both arms are clean
        clean_arms = set(A3["arms"])
        is_clean = np.array([a in clean_arms for a in A0["arms"]])
        # use A3's own matrix for exact clean (same weights/normalisation; arms subset)
        univ3 = d.m_in & A3["karm"] & d.wfin
        M_clean = d.make_matrix(A3, univ3)
        rho_all = d.rho_matrix(A0, M_all)
        rho_clean = d.rho_matrix(A3, M_clean)

        # --- random subsets of k = nA3 arms from A0, same M_all ---
        nA0 = A0["nA"]; k = A3["nA"]
        arms0 = A0["arms"]
        D = d.D
        rng = np.random.default_rng(SEED + 100 * gi)
        rhos_sub = np.empty(NREP)
        top_share_sub = np.empty(NREP)
        for t in range(NREP):
            sel = rng.choice(nA0, k, replace=False)
            idx = np.sort(sel)
            # pairs among selected arms, different chromosomes, in D
            sims = []
            vals = []
            for a_i in range(len(idx)):
                i = idx[a_i]
                for b_i in range(a_i + 1, len(idx)):
                    j = idx[b_i]
                    if arms0[i].rsplit("_", 1)[0] == arms0[j].rsplit("_", 1)[0]:
                        continue
                    if (arms0[i], arms0[j]) not in D:
                        continue
                    sims.append(1.0 - D[(arms0[i], arms0[j])])
                    vals.append(M_all[i, j])
            rhos_sub[t] = fast_rho_xy(np.array(sims), np.array(vals))
        finite = rhos_sub[np.isfinite(rhos_sub)]
        mean, sd = float(finite.mean()), float(finite.std(ddof=1))
        out.append([G, 50000, "clean_vs_random_arm_subsets", "rho", rho_clean, k, NREP,
                    mean, sd, float(np.percentile(finite, 2.5)), float(np.percentile(finite, 97.5)),
                    float(np.mean(finite >= rho_clean)), float(np.mean(finite <= rho_clean)),
                    float((rho_clean - mean) / sd) if sd > 0 else np.nan,
                    float(np.mean(rhos_sub <= rho_all))])
        # --- random contact thinning of all-arm exact universe at n_clean ---
        n_clean = int(univ3.sum())
        univ_idx = np.nonzero(univ)[0]
        rng2 = np.random.default_rng(SEED + 100 * gi + 1)
        # rho on all arms
        II, JJ = A0["II"], A0["JJ"]
        s0 = A0["sim_pairs"]
        rhos_thin = np.empty(NREP)
        rhos_thin_cleanpairs = np.empty(NREP)
        # A0 pair indices restricted to clean arms
        cl = np.array([is_clean[i] and is_clean[j] for i, j in zip(II, JJ)])
        s_clean_pairs = s0[cl]
        for t in range(NREP):
            pick = rng2.choice(len(univ_idx), n_clean, replace=False)
            idx = univ_idx[pick]
            v = A0["val"][idx]
            M = np.zeros((nA0, nA0))
            np.add.at(M, (A0["a1"][idx], A0["a2"][idx]), v)
            np.add.at(M, (A0["a2"][idx], A0["a1"][idx]), v)
            rhos_thin[t] = fast_rho_xy(s0, M[II, JJ])
            rhos_thin_cleanpairs[t] = fast_rho_xy(s_clean_pairs, M[II, JJ][cl])
        for label, arr in (("clean_vs_all_arm_thinning_same_n_rho_allarms", rhos_thin),
                           ("clean_vs_all_arm_thinning_same_n_rho_cleanpairs", rhos_thin_cleanpairs)):
            f = arr[np.isfinite(arr)]
            m, s = float(f.mean()), float(f.std(ddof=1))
            out.append([G, 50000, label, "rho", rho_clean, n_clean, NREP, m, s,
                        float(np.percentile(f, 2.5)), float(np.percentile(f, 97.5)),
                        float(np.mean(f >= rho_clean)), float(np.mean(f <= rho_clean)),
                        float((rho_clean - m) / s) if s > 0 else np.nan,
                        float(np.mean(f <= rho_all))])
        # also record the all-arm and clean actuals
        out.append([G, 50000, "actual_exact_all_arms", "rho", rho_all, int(univ.sum()), 0,
                    np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan])
        out.append([G, 50000, "actual_exact_clean_arms", "rho", rho_clean, n_clean, 0,
                    np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan])

        # --- leave-one-arm-out on all-arm exact matrix ---
        for ii, arm in enumerate(arms0):
            keep = [j for j in range(nA0) if j != ii]
            sims, vals = [], []
            for a_i in range(len(keep)):
                i = keep[a_i]
                for b_i in range(a_i + 1, len(keep)):
                    j = keep[b_i]
                    if arms0[i].rsplit("_", 1)[0] == arms0[j].rsplit("_", 1)[0]:
                        continue
                    if (arms0[i], arms0[j]) not in D:
                        continue
                    sims.append(1.0 - D[(arms0[i], arms0[j])])
                    vals.append(M_all[i, j])
            r = fast_rho_xy(np.array(sims), np.array(vals))
            # contacts involving this arm (exact universe)
            idx_in = np.nonzero(univ)[0]
            mask_arm = (A0["a1"][idx_in] == ii) | (A0["a2"][idx_in] == ii)
            cnt = int(mask_arm.sum()); wt = float(A0["val"][idx_in][mask_arm].sum() / 2)
            loo_rows.append([G, 50000, arm, int(arm in d.EXM_g), r, r - rho_all, cnt, wt])

        # --- composition of excluded vs clean arms ---
        idx_in = np.nonzero(univ)[0]
        a1i, a2i = A0["a1"][idx_in], A0["a2"][idx_in]
        excl_flag = np.array([a in d.EXM_g for a in arms0])
        inv_excl = excl_flag[a1i] | excl_flag[a2i]
        # similarity class per pair using A0 classes
        pair_cls = np.full(d.nP, -1, int)
        for idxk in idx_in:
            i, j = A0["a1"][idxk], A0["a2"][idxk]
            c = A0["cls_map"].get(frozenset((i, j)), -1)
            pair_cls[idxk] = c
        v = A0["val"][idx_in]
        tot = float(v.sum())
        rowsC = []
        for label, m in (("excluded_involving", inv_excl), ("clean_clean", ~inv_excl)):
            vv = v[m]
            rowsC.append([G, 50000, label, int(m.sum()), float(vv.sum()),
                          float(vv.sum() / tot) if tot > 0 else np.nan,
                          *[float(vv[pair_cls[idx_in][m] == c].sum() /
                                  max(vv.sum(), 1e-300)) for c in range(3)]])
        comp_rows += rowsC
        # mean similarity among clean-arm pairs vs random k-arm subsets
        mean_sim_clean = float(np.mean(A3["sim_pairs"]))
        sim_mean_sub = []
        for t in range(1000):
            sel = rng.choice(nA0, k, replace=False)
            idx = np.sort(sel)
            sims = []
            for a_i in range(len(idx)):
                i = idx[a_i]
                for b_i in range(a_i + 1, len(idx)):
                    j = idx[b_i]
                    if arms0[i].rsplit("_", 1)[0] == arms0[j].rsplit("_", 1)[0]:
                        continue
                    if (arms0[i], arms0[j]) not in D:
                        continue
                    sims.append(1.0 - D[(arms0[i], arms0[j])])
            sim_mean_sub.append(np.mean(sims))
        sim_mean_sub = np.array(sim_mean_sub)
        msim = float(np.mean(sim_mean_sub)); ssim = float(np.std(sim_mean_sub, ddof=1))
        out.append([G, 50000, "clean_mean_similarity_vs_random_arm_subsets", "mean_sim", mean_sim_clean,
                    k, 1000, msim, ssim, float(np.percentile(sim_mean_sub, 2.5)),
                    float(np.percentile(sim_mean_sub, 97.5)), float(np.mean(sim_mean_sub >= mean_sim_clean)),
                    float(np.mean(sim_mean_sub <= mean_sim_clean)),
                    float((mean_sim_clean - msim) / ssim) if ssim > 0 else np.nan,
                    np.nan])
        print(f"# {G} done", flush=True)

    write_tsv(f"{OUTDIR}/clean_arm_exclusion.tsv",
              ["genome", "res", "analysis", "statistic", "value", "n", "null_nrep", "null_mean",
               "null_sd", "null_q025", "null_q975", "frac_null_ge", "frac_null_le", "z",
               "frac_null_le_all_arm_rho"], out)
    write_tsv(f"{OUTDIR}/clean_arm_leave_one_out.tsv",
              ["genome", "res", "arm", "excluded_100pct", "rho_without", "delta_rho",
               "n_contacts_involving_arm", "weight_involving_arm_half"], loo_rows)
    write_tsv(f"{OUTDIR}/clean_arm_composition.tsv",
              ["genome", "res", "group", "n_contacts", "total_val", "val_share",
               "low_val_share", "third_val_share", "top_val_share"], comp_rows)
    print("wrote clean-arm tables")


if __name__ == "__main__":
    main()
