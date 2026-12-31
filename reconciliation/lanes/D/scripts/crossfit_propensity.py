#!/usr/bin/env python3
"""Lane D: cross-fitted arm-propensity test.

Fit per-arm effects + covariates WITHOUT similarity classes on a random half of the arm
pairs, then estimate the top/third similarity-class coefficients on the held-out half with
the training arm propensities used as a fixed offset. If the clean-flank similarity signal is
only arm-level clustering, the held-out class ratio should collapse toward 1; if pair-level
similarity carries information beyond training arm propensity, it should persist.

Output: tables/crossfit_propensity.tsv (per-split coefficients) and
        tables/crossfit_summary.tsv (median and 2.5/97.5% quantiles).
"""
import os, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_lib as sl
import analyze_flanks as af
import six_genome_poisson as sg

OUT = "/home/erikg/phrs/reconciliation/lanes/D/tables"
MAT = f"{OUT}/matrices"
NS = 100
SEED = 20261237


def crossfit_single(df, cfg, nsplit=NS, seed=SEED):
    off = np.zeros(len(df)) if af.offset_type_for(cfg) == "none" else np.log(df.n_ends_a.values * df.n_ends_b.values)
    X, names, info = sl.build_design(df, covs=af.FULL_COVS, arm_effects=True, class_mode=None)
    y = df.contact.values
    rng = np.random.default_rng(seed)
    rows = []
    n = len(df)
    for t in range(nsplit):
        perm = rng.permutation(n); nt = n // 2
        tr = np.sort(perm[:nt]); te = np.sort(perm[nt:])
        # fit no-class propensity model on training half
        btr = sl.glm_poisson(X[tr], y[tr], off=off[tr], ridge=1e-3)["b"]
        eta_te = X[te] @ btr + off[te]
        Z = np.column_stack([np.ones(len(te)), df.top.values[te].astype(float), df.third.values[te].astype(float)])
        fit = sl.glm_poisson(Z, y[te], off=eta_te, ridge=1e-3)
        rows.append(dict(dataset=f"{df.genome.iloc[0]}:{cfg}", split=t,
                         top_coef=float(np.exp(fit["b"][1])), third_coef=float(np.exp(fit["b"][2])),
                         n_train=len(tr), n_test=len(te), converged=int(fit["converged"])))
    return rows


def crossfit_six(wn, nsplit=NS, seed=SEED):
    U, rows = sg.rows_for(wn, 3, set())
    X, y, off, top, mid, sim, si = sg.design(rows, U, cov_mode="full", arm_effects=True, class_mode=None)
    rng = np.random.default_rng(seed + 10)
    out = []
    n = len(rows)
    for t in range(nsplit):
        perm = rng.permutation(n); nt = n // 2
        tr = np.sort(perm[:nt]); te = np.sort(perm[nt:])
        btr = sl.glm_poisson(X[tr], y[tr], off=off[tr], ridge=1e-3)["b"]
        eta_te = X[te] @ btr + off[te]
        Z = np.column_stack([np.ones(len(te)), top[te], mid[te]])
        fit = sl.glm_poisson(Z, y[te], off=eta_te, ridge=1e-3)
        out.append(dict(dataset=f"six_genome:{wn}", split=t,
                        top_coef=float(np.exp(fit["b"][1])), third_coef=float(np.exp(fit["b"][2])),
                        n_train=len(tr), n_test=len(te), converged=int(fit["converged"])))
    return out


def main():
    D, _ = sl.load_dist(); comm = sl.load_communities(); meta = {g: sl.arm_metadata(g) for g in ("CHM13", "HG002")}
    q = sl.global_class_cuts(D)
    rows = []
    for g in ("CHM13", "HG002"):
        for cfg in ("pub50_all", "exclean_all", "exclean_m3", "cnt_0-100kb_main_m3"):
            df = sl.pair_frame(g, cfg, f"{MAT}/{g}_{cfg}.tsv", D, comm, meta[g], q)
            rows += crossfit_single(df, cfg)
    for wn in ("0-100kb", "100-600kb"):
        rows += crossfit_six(wn)
    d = pd.DataFrame(rows)
    d.to_csv(f"{OUT}/crossfit_propensity.tsv", sep="\t", index=False)
    summ = []
    for ds, qd in d.groupby("dataset"):
        for col in ("top_coef", "third_coef"):
            x = qd[col].dropna().values
            summ.append(dict(dataset=ds, quantity=col, n=len(x), median=float(np.median(x)),
                             lo=float(np.percentile(x, 2.5)), hi=float(np.percentile(x, 97.5)),
                             share_gt_1=float(np.mean(x > 1))))
    pd.DataFrame(summ).to_csv(f"{OUT}/crossfit_summary.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ).to_string(index=False))


if __name__ == "__main__":
    main()
