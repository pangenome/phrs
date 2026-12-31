#!/usr/bin/env python3
"""Lane D: same arm-pair matrix, different statistics, for CHM13 and HG002 flank matrices.

For each matrix configuration (published 50 kb bins, exact 100 kb windows, clean arms,
filtered ladders, places-count margins/windows) computes on the *same* arm-pair matrix:
  Mantel/Spearman (arm permutation p with shared permutations; arm bootstrap CI;
  chromosome-block bootstrap CI)
  partial Mantel with paper covariates and with A/B + Alu/L1 covariates
  degree-corrected odds ratio (oe) Spearman
  B/W (between/within community mean contact) with community permutation p
  Poisson log-linear models: full (arm effects + covariates + top/third similarity classes),
  no-arm, no-covariate, neither, dissimilar baseline, continuous similarity, community
  indicator, offset sensitivity.
Outputs:
  tables/statistics_matrix.tsv
  tables/poisson_bootstrap.tsv
  tables/bw_haplotype_published.tsv
"""
import collections, csv, itertools, json, math, os, sys, time
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_lib as sl

ROOT = "/home/erikg/phrs"
OUT = f"{ROOT}/reconciliation/lanes/D/tables"
MAT = f"{OUT}/matrices"

CORE = ["pub50_all", "pub50_clean", "ex_all", "ex_m3", "exclean_all",
        "exclean_mapq2", "exclean_m3", "exclean_m9", "exclean_mapq2_m3"]
COUNT_CFG = [
    "cnt_0-100kb_main_m1", "cnt_0-100kb_main_m2", "cnt_0-100kb_main_m3", "cnt_0-100kb_main_m9",
    "cnt_0-100kb_main_m3_mq2", "cnt_0-100kb_all_m3", "cnt_0-100kb_noXY_m3",
    "cnt_100-600kb_main_m1", "cnt_100-600kb_main_m2", "cnt_100-600kb_main_m3", "cnt_100-600kb_main_m9",
    "cnt_100-600kb_all_m3", "cnt_100-600kb_noXY_m3",
]
# covariates as in fb_pois.py (compartment/alu/l1 differences + same type + size ratio)
FB_COVS = ["same_type", "abs_log_chrom_size", "abs_compartment", "abs_alu", "abs_l1"]
FULL_COVS = ["same_type", "abs_log_chrom_size", "acro_count", "sex_count",
             "abs_log_phr_len", "abs_compartment", "abs_alu", "abs_l1"]
PART_PAPER = ["same_type", "acro_count", "sex_count", "sum_log_phr_len",
              "sum_log_chrom_size", "abs_log_chrom_size", "log_prop_sum"]
PART_ARMC = ["same_type", "acro_count", "sex_count", "sum_log_phr_len",
             "sum_log_chrom_size", "abs_log_chrom_size", "log_prop_sum",
             "sum_compartment", "abs_compartment", "sum_alu", "abs_alu", "sum_l1", "abs_l1"]
NPERM = 2000
NBOOT = 1000


def offset_type_for(cfg):
    return "none" if not cfg.startswith("cnt_") else "n_ends"


def oe_stats(df):
    arms = sorted(set(df.arm_a) | set(df.arm_b))
    deg = {a: 0.0 for a in arms}
    for a, b, y in zip(df.arm_a, df.arm_b, df.contact):
        deg[a] += y; deg[b] += y
    r = np.array([deg[a] for a in arms])
    if r.sum() <= 0 or (r <= 0).any():
        keep = r > 0
    else:
        keep = np.ones(len(r), bool)
    if keep.sum() < 5:
        return dict(oe_rho=np.nan, oe_n_pairs=0, oe_n_arms=int(keep.sum()))
    E = np.outer(r, r) / r.sum()
    ai = {a: i for i, a in enumerate(arms)}
    vals = []
    for a, b, y in zip(df.arm_a, df.arm_b, df.contact):
        ia, ib = ai[a], ai[b]
        if E[ia, ib] > 0 and keep[ia] and keep[ib]:
            vals.append((1.0 - 0, y / E[ia, ib], a, b))
    if len(vals) < 5:
        return dict(oe_rho=np.nan, oe_n_pairs=len(vals), oe_n_arms=int(keep.sum()))
    # similarity from df rows
    m = df.set_index(["arm_a", "arm_b"])
    xs = [m.loc[(a, b), "similarity"] if (a, b) in m.index else m.loc[(b, a), "similarity"]
          for _, _, a, b in vals]
    ys = [v[1] for v in vals]
    return dict(oe_rho=float(spearmanr(xs, ys)[0]), oe_n_pairs=len(vals), oe_n_arms=int(keep.sum()))


def pois_columns(df, cfg):
    off_main = offset_type_for(cfg)
    out = {}
    # full model
    fit, mu = sl.fit_and_predict(df, covs=FULL_COVS, arm_effects=True, class_mode="top_third", offset_type=off_main)
    rt = sl.ratio_from_class_fit(fit, mu, df, "top_third")
    out["pois_full_top_coef"] = rt.get("top_coef", np.nan)
    out["pois_full_third_coef"] = rt.get("third_coef", np.nan)
    out["pois_full_n_iter"] = fit["n_iter"]
    out["pois_full_converged"] = int(fit["converged"])
    # fb-style covariate set
    fit_fb, mu_fb = sl.fit_and_predict(df, covs=FB_COVS, arm_effects=True, class_mode="top_third", offset_type=off_main)
    out["pois_fbcov_top_coef"] = sl.ratio_from_class_fit(fit_fb, mu_fb, df, "top_third").get("top_coef", np.nan)
    # no arm effects (but covariates)
    fit_na, mu_na = sl.fit_and_predict(df, covs=FULL_COVS, arm_effects=False, class_mode="top_third", offset_type=off_main)
    out["pois_noarm_top_coef"] = sl.ratio_from_class_fit(fit_na, mu_na, df, "top_third").get("top_coef", np.nan)
    # arm effects, no covariates
    fit_nc, mu_nc = sl.fit_and_predict(df, covs=(), arm_effects=True, class_mode="top_third", offset_type=off_main)
    out["pois_nocov_arm_top_coef"] = sl.ratio_from_class_fit(fit_nc, mu_nc, df, "top_third").get("top_coef", np.nan)
    # neither
    fit_ne, mu_ne = sl.fit_and_predict(df, covs=(), arm_effects=False, class_mode="top_third", offset_type=off_main)
    rtne = sl.ratio_from_class_fit(fit_ne, mu_ne, df, "top_third")
    out["pois_neither_top_coef"] = rtne.get("top_coef", np.nan)
    out["pois_neither_third_coef"] = rtne.get("third_coef", np.nan)
    # dissimilar baseline
    fit_d, mu_d = sl.fit_and_predict(df, covs=FULL_COVS, arm_effects=True, class_mode="top_third",
                                     offset_type=off_main, low_only=True)
    rtd = sl.ratio_from_class_fit(fit_d, mu_d, df, "top_third")
    out["pois_dissimilar_top_ratio"] = rtd.get("top_ratio", np.nan)
    out["pois_dissimilar_third_ratio"] = rtd.get("third_ratio", np.nan)
    # continuous similarity (standardised): joint and no arm
    fit_c, _ = sl.fit_and_predict(df, covs=FULL_COVS, arm_effects=True, class_mode=None,
                                  sim_mode="std", offset_type=off_main)
    bc = fit_c["b"][fit_c["info"]["sim"]["sim_col"]]
    sd = fit_c["info"]["sim"]["sim_sd"]
    out["pois_cont_full_per_sd"] = float(np.exp(bc))
    out["pois_cont_full_per_0.1"] = float(np.exp(bc / sd * 0.1)) if sd > 0 else np.nan
    simv = df.similarity.values
    if (simv > df.q3.values[0]).any() and (simv <= df.q2.values[0]).any():
        out["pois_cont_full_top_vs_low_at_mean"] = float(
            np.exp(bc / sd * (simv[simv > df.q3.values[0]].mean() - simv[simv <= df.q2.values[0]].mean())))
    else:
        out["pois_cont_full_top_vs_low_at_mean"] = np.nan
    fit_cn, _ = sl.fit_and_predict(df, covs=FULL_COVS, arm_effects=False, class_mode=None,
                                   sim_mode="std", offset_type=off_main)
    bcn = fit_cn["b"][fit_cn["info"]["sim"]["sim_col"]]; sdn = fit_cn["info"]["sim"]["sim_sd"]
    out["pois_cont_noarm_per_0.1"] = float(np.exp(bcn / sdn * 0.1)) if sdn > 0 else np.nan
    # continuous on shared-sequence pairs only (S>0)
    if (simv > 0).sum() > 10:
        dfs = df[df.similarity > 0].copy()
        # recompute classes among shared pairs
        c2, c3 = np.quantile(dfs.similarity.values, [.5, .75])
        dfs["top"] = (dfs.similarity > c3).astype(int)
        dfs["third"] = ((dfs.similarity > c2) & (dfs.similarity <= c3)).astype(int)
        dfs["low"] = (dfs.similarity <= c2).astype(int)
        fcs, _ = sl.fit_and_predict(dfs, covs=FULL_COVS, arm_effects=True, class_mode=None,
                                    sim_mode="std", offset_type=off_main)
        bcs = fcs["b"][fcs["info"]["sim"]["sim_col"]]; sds = fcs["info"]["sim"]["sim_sd"]
        out["pois_cont_shared_arm_per_0.1"] = float(np.exp(bcs / sds * 0.1)) if sds > 0 else np.nan
        fcs2, mus2 = sl.fit_and_predict(dfs, covs=FULL_COVS, arm_effects=True, class_mode="top_third", offset_type=off_main)
        out["pois_shared_top_coef"] = sl.ratio_from_class_fit(fcs2, mus2, dfs, "top_third").get("top_coef", np.nan)
    else:
        out["pois_cont_shared_arm_per_0.1"] = np.nan
        out["pois_shared_top_coef"] = np.nan
    # community indicator in the same full model (model-based B/W)
    fit_com, mu_com = sl.fit_and_predict(df, covs=FULL_COVS, arm_effects=True, class_mode="community",
                                         offset_type=off_main)
    out["pois_community_full_coef"] = sl.ratio_from_class_fit(fit_com, mu_com, df, "community").get("community_coef", np.nan)
    # offset sensitivity: none for count matrices; n_ends for weighted density
    alt = "none" if off_main == "n_ends" else "n_ends"
    fit_alt, mu_alt = sl.fit_and_predict(df, covs=FULL_COVS, arm_effects=True, class_mode="top_third", offset_type=alt)
    out["pois_full_alt_offset_top_coef"] = sl.ratio_from_class_fit(fit_alt, mu_alt, df, "top_third").get("top_coef", np.nan)
    return out


def bootstrap_poisson(df, cfg, nboot=100, seed=20261233):
    """Arm-resampling bootstrap of the full joint and no-arm Poisson top ratio."""
    arms = sorted(set(df.arm_a) | set(df.arm_b))
    ai = {a: i for i, a in enumerate(arms)}
    off = offset_type_for(cfg)
    rng = np.random.default_rng(seed)
    rows = []
    for t in range(nboot):
        c = np.bincount(rng.integers(len(arms), size=len(arms)), minlength=len(arms))
        wmap = lambda d: np.array([c[ai[a]] * c[ai[b]] for a, b in zip(d.arm_a, d.arm_b)], float)
        try:
            fit, mu = sl.fit_and_predict(df, covs=FULL_COVS, arm_effects=True, class_mode="top_third",
                                         offset_type=off, weights=wmap, ridge=1e-3)
            r = sl.ratio_from_class_fit(fit, mu, df, "top_third")
            fit2, mu2 = sl.fit_and_predict(df, covs=FULL_COVS, arm_effects=False, class_mode="top_third",
                                           offset_type=off, weights=wmap, ridge=1e-3)
            r2 = sl.ratio_from_class_fit(fit2, mu2, df, "top_third")
            rows.append(dict(genome=df.genome.iloc[0], config=cfg, draw=t,
                             top_coef_full=r.get("top_coef", np.nan),
                             top_coef_noarm=r2.get("top_coef", np.nan),
                             converged=int(fit["converged"] and fit2["converged"])))
        except Exception as e:
            rows.append(dict(genome=df.genome.iloc[0], config=cfg, draw=t,
                             top_coef_full=np.nan, top_coef_noarm=np.nan, converged=0))
    return pd.DataFrame(rows)


def haplotype_bw():
    comm = sl.load_communities()
    out = []
    for g in ("CHM13", "HG002"):
        labs, M = sl.read_matrix(f"{MAT}/{g}_pub50_all_haplotype.tsv")
        base = [sl.arm_of(a) for a in labs]
        chrom = [sl.chrom_of(a) for a in base]
        n = len(labs)
        ai = {a: i for i, a in enumerate(base)}
        commv = np.array([comm.get(a) for a in base], dtype=object)
        for inter in (False, True):
            w, b = [], []
            for i, j in itertools.combinations(range(n), 2):
                if inter and chrom[i] == chrom[j]:
                    continue
                same = commv[i] is not None and commv[i] == commv[j]
                (w if same else b).append(M[i, j])
            out.append(dict(genome=g, pairs="inter" if inter else "all", n_within=len(w), n_between=len(b),
                            within_mean=float(np.mean(w)) if w else np.nan,
                            between_mean=float(np.mean(b)) if b else np.nan,
                            BW=float(np.mean(b) / np.mean(w)) if w and np.mean(w) > 0 else np.nan))
    return pd.DataFrame(out)


def main():
    D, Dall = sl.load_dist()
    comm = sl.load_communities()
    qcuts = sl.global_class_cuts(D)
    rows = []
    boot_rows = []
    for genome in ("CHM13", "HG002"):
        meta = sl.arm_metadata(genome)
        for cfg in CORE + COUNT_CFG:
            p = f"{MAT}/{genome}_{cfg}.tsv"
            if not os.path.exists(p):
                print("missing", p, flush=True); continue
            t0 = time.time()
            df = sl.pair_frame(genome, cfg, p, D, comm, meta, qcuts)
            if len(df) < 10:
                continue
            r = dict(genome=genome, config=cfg,
                     matrix_type=("places_counts" if cfg.startswith("cnt_") else "weighted_density"),
                     offset=offset_type_for(cfg),
                     n_arms=len(set(df.arm_a) | set(df.arm_b)),
                     n_pairs=len(df), contact_sum=float(df.contact.sum()),
                     n_nonzero_pairs=int((df.contact > 0).sum()),
                     n_arms_no_contact=int(sum(1 for a in set(df.arm_a) | set(df.arm_b)
                                                if df.loc[(df.arm_a == a) | (df.arm_b == a), "contact"].sum() == 0)),
                     n_top=int(df.top.sum()), n_third=int(df.third.sum()), n_low=int(df.low.sum()),
                     q50=float(df.q2.iloc[0]), q75=float(df.q3.iloc[0]))
            ms = sl.mantel_stats(df, nperm=NPERM, seed=20261230, kind_perm=False)
            r.update({k: v for k, v in ms.items()})
            # permutation of similarity within arm kinds (999 perms for all, enough for a null description)
            mk = sl.mantel_stats(df, nperm=999, seed=20261234, kind_perm=True)
            r["mantel_kindperm_p"] = mk["mantel_p_perm"]
            r["mantel_kindperm_null_median"] = mk["mantel_null_median"]
            r["mantel_kindperm_null_lo"] = mk["mantel_null_lo"]
            r["mantel_kindperm_null_hi"] = mk["mantel_null_hi"]
            # partial Mantel with paper covariates
            pp = sl.partial_mantel(df, PART_PAPER, nperm=0)
            r["partial_paper_rho"] = pp["partial_rho"]
            r["partial_paper_n"] = pp["n"]
            ppc = sl.partial_mantel(df, PART_ARMC, nperm=0)
            r["partial_armcov_rho"] = ppc["partial_rho"]
            r["partial_armcov_n"] = ppc["n"]
            r.update(oe_stats(df))
            bw = sl.bw_stats(df, nperm=1000, seed=20261232)
            r.update({k: bw[k] for k in ("BW", "within_mean", "between_mean", "n_within", "n_between", "BW_perm_p")})
            r.update(pois_columns(df, cfg))
            rows.append(r)
            print(f"{genome} {cfg}: n={len(df)} rho={r['mantel_rho']:.3f} BW={r['BW']:.3g} "
                  f"pois_full={r['pois_full_top_coef']:.3g} noarm={r['pois_noarm_top_coef']:.3g} "
                  f"({time.time()-t0:.1f}s)", flush=True)
            if cfg in CORE:
                b = bootstrap_poisson(df, cfg, nboot=100)
                b["genome"] = genome; b["config"] = cfg
                boot_rows.append(b)
    pd.DataFrame(rows).to_csv(f"{OUT}/statistics_matrix.tsv", sep="\t", index=False)
    if boot_rows:
        pd.concat(boot_rows).to_csv(f"{OUT}/poisson_bootstrap.tsv", sep="\t", index=False)
    haplotype_bw().to_csv(f"{OUT}/bw_haplotype_published.tsv", sep="\t", index=False)
    print("wrote", f"{OUT}/statistics_matrix.tsv", len(rows), "rows", flush=True)


if __name__ == "__main__":
    main()
