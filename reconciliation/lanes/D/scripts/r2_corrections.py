#!/usr/bin/env python3
"""Lane D round 2: corrected eligible-arm diagnostics, proper uncertainty on the
actual 33-arm universe, and biological-arm-pair grouped cross-validation.

Inputs: six-genome flank rows from six_genome_poisson.py (places-based counts,
margin>=3, clean arms per genome), fixed final33 similarity.
Outputs:
  tables/r2_eligible_arms.tsv
  tables/r2_arm_diagnostics.tsv
  tables/r2_resampling_eligible.tsv
  tables/r2_resampling_draws.tsv
  tables/r2_crossfit_grouped.tsv
  tables/r2_crossfit_grouped_draws.tsv
"""
import collections, itertools, os, sys, time
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_lib as sl
import six_genome_poisson as sg

OUT = "/home/erikg/phrs/reconciliation/lanes/D/tables"
SEED = 20261240
ACRO_P = sl.ACRO_P
SEX = {"chrX", "chrY"}


def arm_kind(a):
    if a in ACRO_P:
        return "acro_p"
    c = sl.chrom_of(a)
    if c in SEX:
        return "sex_p" if a.endswith("_p") else "sex_q"
    return "auto_p" if a.endswith("_p") else "auto_q"


def eligible_rows(wn):
    U0, rows = sg.rows_for(wn, 3, set())
    arms = sorted({r["a"] for r in rows} | {r["b"] for r in rows})
    return arms, rows


def design_X(rows, arms, cov_mode="full", arm_effects=True, class_mode="top_third"):
    X, y, off, top, mid, sim, info = sg.design(rows, arms, cov_mode=cov_mode,
                                               arm_effects=arm_effects,
                                               class_mode=class_mode)
    return X, y, off, top, mid, sim, info


def fit_ratio(rows, arms, cov_mode="full", arm_effects=True, class_mode="top_third",
              low_only=False, w=None):
    """Fit one Poisson model (optionally frequency-weighted) and return ratios."""
    X, y, off, top, mid, sim, info = design_X(rows, arms, cov_mode, arm_effects, class_mode)
    if low_only:
        mask = (top + mid) == 0
        ww = None if w is None else w[mask]
        bf = sl.glm_poisson(X[mask], y[mask], off=off[mask], w=ww, ridge=1e-3)
        mu = np.exp(np.clip(X @ bf["b"] + off, -30, 30)) * bf["scale"]
        wt = np.ones(len(rows)) if w is None else w
        out = {}
        for lab, m in (("top", top == 1), ("third", mid == 1)):
            out[f"{lab}_ratio"] = float((wt[m] * y[m]).sum() / max((wt[m] * mu[m]).sum(), 1e-300))
        out["b"] = bf["b"]
        return out
    bf = sl.glm_poisson(X, y, off=off, w=w, ridge=1e-3)
    out = {}
    if class_mode == "top_third":
        out["top_coef"] = float(np.exp(bf["b"][info["top_col"]]))
        out["third_coef"] = float(np.exp(bf["b"][info["third_col"]]))
    elif class_mode == "top_only":
        out["top_coef"] = float(np.exp(bf["b"][info["top_col"]]))
    out["b"] = bf["b"]
    return out


def arm_effects_matrix(b, arms, cov_mode, arm_effects=True):
    nG = len(sg.GEN)
    ncov = 3 if cov_mode == "fb" else (8 if cov_mode == "full" else 0)
    nZ = nG * len(arms)
    start = 0  # no shared class columns for class_mode=None? caller passes with classes: classes at end
    return b


def diagnostics_for_window(wn):
    arms, rows = eligible_rows(wn)
    nG = len(sg.GEN)
    res = {}
    # effects from full joint, fb joint, dissimilar full, and no-class model
    Xf, y, off, top, mid, sim, inf = design_X(rows, arms, "full", True, "top_third")
    bf = sl.glm_poisson(Xf, y, off=off, ridge=1e-3)
    Xfb, *_ = design_X(rows, arms, "fb", True, "top_third")
    bfb = sl.glm_poisson(Xfb, y, off=off, ridge=1e-3)
    # dissimilar: design same as full (classes included but fit on low only)
    mask_low = (top + mid) == 0
    bl = sl.glm_poisson(Xf[mask_low], y[mask_low], off=off[mask_low], ridge=1e-3)
    Xn, *_ = design_X(rows, arms, "full", True, None)
    bn = sl.glm_poisson(Xn, y, off=off, ridge=1e-3)

    def extract(b, cov_mode, class_cols=2):
        # design order: genome intercepts (nG), covariates (nG*ncov), arm effects (nG*nA), classes
        ncov = 3 if cov_mode == "fb" else (8 if cov_mode == "full" else 0)
        start = nG + nG * ncov
        return b[start:start + nG * len(arms)].reshape(nG, len(arms))

    jf = extract(bf["b"], "full", 2)
    jfb = extract(bfb["b"], "fb", 2)
    dis = extract(bl["b"], "full", 2)
    ncl = extract(bn["b"], "full", 0)

    # arm exposure variables over rows (rows are genome x arm pair)
    nt = collections.Counter(); ss = collections.Counter(); deg = collections.Counter()
    present = collections.defaultdict(set)
    for r in rows:
        deg[r["a"]] += r["y"]; deg[r["b"]] += r["y"]
        ss[r["a"]] += r["sim"]; ss[r["b"]] += r["sim"]
        if r["sim"] > sg.q3:
            nt[r["a"]] += 1; nt[r["b"]] += 1
        present[r["a"]].add(r["g"]); present[r["b"]].add(r["g"])

    def avg_effect(mat, a):
        i = arms.index(a)
        vals = [mat[gi, i] for gi, g in enumerate(sg.GEN) if g in present[a]]
        return float(np.mean(vals)) if vals else np.nan

    lev = []
    for a in arms:
        lev.append(dict(window=wn, arm=a, kind=arm_kind(a),
                        n_genomes=len(present[a]),
                        genomes=",".join(sorted(present[a])),
                        degree=float(deg[a]), n_top_partner_rows=int(nt[a]),
                        sum_similarity=float(ss[a]),
                        effect_joint_full=avg_effect(jf, a),
                        effect_joint_fb=avg_effect(jfb, a),
                        effect_dissimilar_full=avg_effect(dis, a),
                        effect_noclass_full=avg_effect(ncl, a)))
    res["arms"] = pd.DataFrame(lev)
    res["rows"] = rows
    res["arms_list"] = arms
    return res


def plan_metadata():
    return None


def main():
    # 1. eligible arms + corrected diagnostics
    all_arm_tabs = []
    diag_rows = []
    for wn in ("0-100kb", "100-600kb"):
        d = diagnostics_for_window(wn)
        all_arm_tabs.append(d["arms"])
        pp = d["arms"]
        for eff in ("effect_joint_full", "effect_joint_fb", "effect_dissimilar_full", "effect_noclass_full"):
            for var in ("degree", "n_top_partner_rows", "sum_similarity"):
                q = pp[[var, eff]].dropna()
                diag_rows.append(dict(window=wn, universe="33_eligible", effect=eff, variable=var,
                                      n=len(q),
                                      spearman_rho=float(spearmanr(q[var], q[eff])[0]),
                                      pearson_rho=float(np.corrcoef(q[var], q[eff])[0, 1])))
        # degree vs exposure variables on eligible rows
        for a_, b_ in (("degree", "n_top_partner_rows"), ("degree", "sum_similarity"),
                       ("n_top_partner_rows", "sum_similarity")):
            diag_rows.append(dict(window=wn, universe="33_eligible", effect="", variable=f"{a_}_vs_{b_}",
                                  n=len(pp), spearman_rho=float(spearmanr(pp[a_], pp[b_])[0]),
                                  pearson_rho=float(np.corrcoef(pp[a_], pp[b_])[0, 1])))
        # 41-row comparison (fill excluded zero-exposure rows with effect 0)
        q41 = pp.copy()
        # reconstruct full 41-arm table from prior props for comparison
        oldp = pd.read_csv(f"{OUT}/six_arm_effect_props_{wn}.tsv", sep="\t")
        for var in ("degree", "n_top_partners", "sum_similarity"):
            oldp[var] = oldp[var].astype(float)
        for a_, b_ in (("degree", "n_top_partners"), ("degree", "sum_similarity")):
            diag_rows.append(dict(window=wn, universe="41_incl_zero_exposure", effect="",
                                  variable=f"{a_}_vs_{b_}", n=len(oldp),
                                  spearman_rho=float(spearmanr(oldp[a_], oldp[b_])[0]),
                                  pearson_rho=float(np.corrcoef(oldp[a_], oldp[b_])[0, 1])))
        for eff in ("effect_joint", "effect_joint_fb", "effect_dissimilar"):
            q41b = oldp[[eff, "degree"]].dropna()
            diag_rows.append(dict(window=wn, universe="33_native_effect_rows", effect=eff,
                                  variable="degree", n=len(q41b),
                                  spearman_rho=float(spearmanr(q41b["degree"], q41b[eff])[0]),
                                  pearson_rho=float(np.corrcoef(q41b["degree"], q41b[eff])[0, 1])))
        # joint vs dissimilar correlations on eligible
        diag_rows.append(dict(window=wn, universe="33_eligible", effect="effect_joint_full_vs_dissimilar",
                              variable="pearson_spearman", n=len(pp),
                              spearman_rho=float(spearmanr(pp.effect_joint_full, pp.effect_dissimilar_full)[0]),
                              pearson_rho=float(np.corrcoef(pp.effect_joint_full, pp.effect_dissimilar_full)[0, 1])))
    pd.concat(all_arm_tabs).to_csv(f"{OUT}/r2_eligible_arms.tsv", sep="\t", index=False)
    pd.DataFrame(diag_rows).to_csv(f"{OUT}/r2_arm_diagnostics.tsv", sep="\t", index=False)
    print("wrote r2_eligible_arms.tsv, r2_arm_diagnostics.tsv", flush=True)

    # 2. resampling on eligible universe (arm bootstrap, chromosome bootstrap, kind permutation)
    rng_global = np.random.default_rng(SEED)
    NB = 200
    NP = 200
    draw_rows = []
    summ_rows = []
    for wn in ("0-100kb", "100-600kb"):
        arms, rows = eligible_rows(wn)
        ai = {a: i for i, a in enumerate(arms)}
        chroms = sorted({sl.chrom_of(a) for a in arms})
        ci = {c: i for i, c in enumerate(chroms)}
        row_ai = np.array([ai[r["a"]] for r in rows])
        row_bi = np.array([ai[r["b"]] for r in rows])
        row_ca = np.array([ci[sl.chrom_of(r["a"])] for r in rows])
        row_cb = np.array([ci[sl.chrom_of(r["b"])] for r in rows])
        # observed
        obs_full = fit_ratio(rows, arms, "full", True, "top_third")
        obs_noarm = fit_ratio(rows, arms, "full", False, "top_third")
        obs_diss = fit_ratio(rows, arms, "full", True, "top_third", low_only=True)
        obs = dict(top_full=obs_full["top_coef"], third_full=obs_full["third_coef"],
                   top_noarm=obs_noarm["top_coef"], third_noarm=obs_noarm["third_coef"],
                   top_diss=obs_diss["top_ratio"], third_diss=obs_diss["third_ratio"])
        obs["log_full_noarm"] = np.log(obs["top_full"] / obs["top_noarm"])
        obs["log_full_diss"] = np.log(obs["top_full"] / obs["top_diss"])
        obs["log_top_third"] = np.log(obs["top_full"] / obs["third_full"])
        for scheme in ("arm", "chromosome"):
            rng = np.random.default_rng(SEED + (1 if wn == "0-100kb" else 2) * 100 + (0 if scheme == "arm" else 1))
            vals = []
            for t in range(NB):
                if scheme == "arm":
                    c = np.bincount(rng.integers(0, len(arms), len(arms)), minlength=len(arms)).astype(float)
                    w = c[row_ai] * c[row_bi]
                else:
                    c = np.bincount(rng.integers(0, len(chroms), len(chroms)), minlength=len(chroms)).astype(float)
                    w = c[row_ca] * c[row_cb]
                keep = w > 0
                if keep.sum() < 50 or len(np.unique(row_ai[keep])) < 10:
                    continue
                rr = [rows[k] for k in np.where(keep)[0]]
                ww = w[keep]
                # sub-universe arms appearing in kept rows
                ua = sorted({r["a"] for r in rr} | {r["b"] for r in rr})
                f = fit_ratio(rr, ua, "full", True, "top_third", w=ww)
                na = fit_ratio(rr, ua, "full", False, "top_third", w=ww)
                ds = fit_ratio(rr, ua, "full", True, "top_third", low_only=True, w=ww)
                rec = dict(window=wn, scheme=scheme, draw=t,
                           top_full=f["top_coef"], third_full=f["third_coef"],
                           top_noarm=na["top_coef"], third_noarm=na["third_coef"],
                           top_diss=ds["top_ratio"], third_diss=ds["third_ratio"])
                rec["log_full_noarm"] = np.log(rec["top_full"] / rec["top_noarm"])
                rec["log_full_diss"] = np.log(rec["top_full"] / rec["top_diss"])
                rec["log_top_third"] = np.log(rec["top_full"] / rec["third_full"])
                vals.append(rec)
                draw_rows.append(rec)
            dfv = pd.DataFrame(vals)
            for k in ("top_full", "third_full", "top_noarm", "third_noarm", "top_diss",
                      "third_diss", "log_full_noarm", "log_full_diss", "log_top_third"):
                x = dfv[k].dropna().values
                if k.startswith("log_"):
                    summ_rows.append(dict(window=wn, scheme=scheme, quantity=k,
                                          observed=float(obs[k]),
                                          boot_median=float(np.median(x)),
                                          boot_lo=float(np.percentile(x, 2.5)),
                                          boot_hi=float(np.percentile(x, 97.5)),
                                          n=len(x)))
                else:
                    obs_k = obs["top_full"] if k == "top_full" else obs.get(k)
                    summ_rows.append(dict(window=wn, scheme=scheme, quantity=k,
                                          observed=float(obs[k]) if k in obs else np.nan,
                                          boot_median=float(np.median(x)),
                                          boot_lo=float(np.percentile(x, 2.5)),
                                          boot_hi=float(np.percentile(x, 97.5)),
                                          n=len(x)))
        # kind permutation
        Xfull, y, off, top0, mid0, sim0, inf = sg.design(rows, arms, cov_mode="full",
                                                         arm_effects=True, class_mode="top_third")
        kinds = collections.defaultdict(list)
        for i, a in enumerate(arms):
            kinds[arm_kind(a)].append(i)
        groups = [v for v in kinds.values() if len(v) >= 2]
        I = np.array([ai[r["a"]] for r in rows]); J = np.array([ai[r["b"]] for r in rows])
        S = np.array([[sg.S.get((a, b), 0.0) for b in arms] for a in arms])
        rng = np.random.default_rng(SEED + (3 if wn == "0-100kb" else 4))
        pv = []
        for t in range(NP):
            p = np.arange(len(arms))
            for g in groups:
                p[g] = rng.permutation(g)
            simp = S[p[I], p[J]]
            Xp = Xfull.copy()
            Xp[:, -2] = (simp > sg.q3).astype(float)
            Xp[:, -1] = ((simp > sg.q2) & (simp <= sg.q3)).astype(float)
            b = sl.glm_poisson(Xp, y, off=off, ridge=1e-3)
            pv.append((np.exp(b["b"][-2]), np.exp(b["b"][-1])))
            draw_rows.append(dict(window=wn, scheme="kind_perm", draw=t,
                                  top_full=float(np.exp(b["b"][-2])),
                                  third_full=float(np.exp(b["b"][-1])),
                                  top_noarm=np.nan, third_noarm=np.nan,
                                  top_diss=np.nan, third_diss=np.nan,
                                  log_full_noarm=np.nan, log_full_diss=np.nan,
                                  log_top_third=np.nan))
        pv = np.array(pv)
        summ_rows.append(dict(window=wn, scheme="kind_perm", quantity="top_full",
                              observed=float(obs["top_full"]), boot_median=float(np.median(pv[:, 0])),
                              boot_lo=float(np.percentile(pv[:, 0], 2.5)),
                              boot_hi=float(np.percentile(pv[:, 0], 97.5)),
                              n=len(pv), p_perm=float((1 + np.sum(pv[:, 0] >= obs["top_full"] - 1e-12)) / (1 + len(pv)))))
        summ_rows.append(dict(window=wn, scheme="kind_perm", quantity="third_full",
                              observed=float(obs["third_full"]), boot_median=float(np.median(pv[:, 1])),
                              boot_lo=float(np.percentile(pv[:, 1], 2.5)),
                              boot_hi=float(np.percentile(pv[:, 1], 97.5)),
                              n=len(pv)))
        print("resampled", wn, "groups", {k: len(v) for k, v in kinds.items()}, flush=True)
    pd.DataFrame(summ_rows).to_csv(f"{OUT}/r2_resampling_eligible.tsv", sep="\t", index=False)
    pd.DataFrame(draw_rows).to_csv(f"{OUT}/r2_resampling_draws.tsv", sep="\t", index=False)
    print("wrote r2_resampling_eligible.tsv / draws", flush=True)

    # 3. grouped cross-validation by biological arm pair across genomes
    cf_rows = []
    cf_draws = []
    for wn in ("0-100kb", "100-600kb"):
        arms, rows = eligible_rows(wn)
        X, y, off, top, mid, sim, info = design_X(rows, arms, "full", True, None)
        pair_id = np.array([f"{r['a']}|{r['b']}" for r in rows])
        groups = sorted(set(pair_id))
        gi = {g: i for i, g in enumerate(groups)}
        gidx = np.array([gi[p] for p in pair_id])
        n = len(rows)
        # 100 random half-pair grouped splits
        rng = np.random.default_rng(SEED + (10 if wn == "0-100kb" else 11))
        for t in range(100):
            perm = rng.permutation(len(groups))
            half = set(perm[: len(groups) // 2])
            tr = np.array([gidx[k] in half for k in range(n)])
            te = ~tr
            if tr.sum() < 50 or te.sum() < 50:
                continue
            btr = sl.glm_poisson(X[tr], y[tr], off=off[tr], ridge=1e-3)["b"]
            eta_te = X[te] @ btr + off[te]
            Z = np.column_stack([np.ones(te.sum()), top[te], mid[te]])
            fit = sl.glm_poisson(Z, y[te], off=eta_te, ridge=1e-3)
            rec = dict(window=wn, split=t, n_train=int(tr.sum()), n_test=int(te.sum()),
                       top_coef=float(np.exp(fit["b"][1])), third_coef=float(np.exp(fit["b"][2])),
                       converged=int(fit["converged"]))
            cf_draws.append(rec)
        # 5-fold grouped CV, collect out-of-fold eta and fit one held-out class model
        fold = np.array([gi[p] % 5 for p in pair_id])
        eta_oof = np.full(n, np.nan)
        for f in range(5):
            te = fold == f; tr = ~te
            btr = sl.glm_poisson(X[tr], y[tr], off=off[tr], ridge=1e-3)["b"]
            eta_oof[te] = X[te] @ btr + off[te]
        Z = np.column_stack([np.ones(n), top, mid])
        fit_oof = sl.glm_poisson(Z, y, off=eta_oof, ridge=1e-3)
        # arm/bootstrap CI for held-out class model (fixed eta_oof as offset)
        ai = {a: i for i, a in enumerate(arms)}
        chroms = sorted({sl.chrom_of(a) for a in arms}); ci = {c: i for i, c in enumerate(chroms)}
        ra = np.array([ai[r["a"]] for r in rows]); rb = np.array([ai[r["b"]] for r in rows])
        rca = np.array([ci[sl.chrom_of(r["a"])] for r in rows]); rcb = np.array([ci[sl.chrom_of(r["b"])] for r in rows])
        for scheme in ("arm", "chromosome"):
            rngb = np.random.default_rng(SEED + (20 if wn == "0-100kb" else 21) + (0 if scheme == "arm" else 5))
            tv, thv = [], []
            for k in range(300):
                if scheme == "arm":
                    c = np.bincount(rngb.integers(0, len(arms), len(arms)), minlength=len(arms)).astype(float)
                    w = c[ra] * c[rb]
                else:
                    c = np.bincount(rngb.integers(0, len(chroms), len(chroms)), minlength=len(chroms)).astype(float)
                    w = c[rca] * c[rcb]
                if (w > 0).sum() < 50:
                    continue
                fitw = sl.glm_poisson(Z, y, off=eta_oof, w=w, ridge=1e-3)
                tv.append(np.exp(fitw["b"][1])); thv.append(np.exp(fitw["b"][2]))
            cf_rows.append(dict(window=wn, scheme=scheme, quantity="heldout_5fold",
                                observed=float(np.exp(fit_oof["b"][1])),
                                third_observed=float(np.exp(fit_oof["b"][2])),
                                lo=float(np.percentile(tv, 2.5)), hi=float(np.percentile(tv, 97.5)),
                                third_lo=float(np.percentile(thv, 2.5)), third_hi=float(np.percentile(thv, 97.5)),
                                n=len(tv)))
        # duplicate the point estimate once per scheme
        cf_rows.append(dict(window=wn, scheme="heldout_5fold", quantity="heldout_5fold",
                            observed=float(np.exp(fit_oof["b"][1])),
                            third_observed=float(np.exp(fit_oof["b"][2])),
                            lo=np.nan, hi=np.nan, third_lo=np.nan, third_hi=np.nan, n=n))
        print("crossfit", wn, "unique pairs", len(groups), "oof top", np.exp(fit_oof["b"][1]),
              "third", np.exp(fit_oof["b"][2]), flush=True)
    dfd = pd.DataFrame(cf_draws)
    dfd.to_csv(f"{OUT}/r2_crossfit_grouped_draws.tsv", sep="\t", index=False)
    # summary of 100 grouped splits
    for wn, g in dfd.groupby("window"):
        for col in ("top_coef", "third_coef"):
            x = g[col].dropna().values
            cf_rows.append(dict(window=wn, scheme="grouped_halfpair_splits_100", quantity=col,
                                observed=np.nan, third_observed=np.nan,
                                med=float(np.median(x)), lo=float(np.percentile(x, 2.5)),
                                hi=float(np.percentile(x, 97.5)), n=len(x)))
    pd.DataFrame(cf_rows).to_csv(f"{OUT}/r2_crossfit_grouped.tsv", sep="\t", index=False)
    print("wrote r2_crossfit_grouped.tsv", flush=True)


if __name__ == "__main__":
    main()
