#!/usr/bin/env python3
"""Lane D: continuous similarity vs categorical classes, and similarity-bin shape,
on the same arm-pair matrices.

Outputs:
  tables/continuous_vs_categorical.tsv
  tables/similarity_bins.tsv
  tables/six_matrix_stats.tsv
"""
import collections, itertools, math, os, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.stats import rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_lib as sl
import analyze_flanks as af
import six_genome_poisson as sg

ROOT = "/home/erikg/phrs"
OUT = f"{ROOT}/reconciliation/lanes/D/tables"
MAT = f"{OUT}/matrices"


def fit_single(df, covs, arm_effects=True, class_mode="top_third", sim_mode=None, cfg="pub50_all"):
    off = af.offset_type_for(cfg)
    fit, mu = sl.fit_and_predict(df, covs=covs, arm_effects=arm_effects, class_mode=class_mode,
                                 sim_mode=sim_mode, offset_type=off)
    return fit, mu


def single_dataset(genome, cfg):
    D, _ = sl.load_dist(); comm = sl.load_communities(); meta = sl.arm_metadata(genome); q = sl.global_class_cuts(D)
    df = sl.pair_frame(genome, cfg, f"{MAT}/{genome}_{cfg}.tsv", D, comm, meta, q)
    q2, q3 = q
    simv = df.similarity.values
    low = simv <= q2; top = simv > q3; third = (simv > q2) & (simv <= q3)
    out = dict(dataset=f"{genome}:{cfg}", genome=genome, config=cfg, n_pairs=len(df),
               n_contacts=float(df.contact.sum()),
               q50=q2, q75=q3, mean_sim_low=float(simv[low].mean()), mean_sim_third=float(simv[third].mean()),
               mean_sim_top=float(simv[top].mean()),
               spearman_all=float(spearmanr(simv, df.contact.values)[0]),
               spearman_shared=float(spearmanr(simv[simv > 0], df.contact.values[simv > 0])[0]) if (simv > 0).sum() > 3 else np.nan)
    fit, mu = fit_single(df, af.FULL_COVS, True, "top_third", None, cfg)
    rt = sl.ratio_from_class_fit(fit, mu, df, "top_third")
    out["top_coef"] = rt.get("top_coef", np.nan); out["third_coef"] = rt.get("third_coef", np.nan)
    fitn, mun = fit_single(df, af.FULL_COVS, False, "top_third", None, cfg)
    out["top_coef_noarm"] = sl.ratio_from_class_fit(fitn, mun, df, "top_third").get("top_coef", np.nan)
    for tag, arm_e in (("full", True), ("noarm", False)):
        fitc, _ = fit_single(df, af.FULL_COVS, arm_e, None, "std", cfg)
        bc = fitc["b"][fitc["info"]["sim"]["sim_col"]]; sd = fitc["info"]["sim"]["sim_sd"]
        out[f"cont_{tag}_per_sd"] = float(np.exp(bc))
        out[f"cont_{tag}_per_0.1"] = float(np.exp(bc / sd * 0.1)) if sd > 0 else np.nan
        out[f"cont_{tag}_top_vs_low_at_mean"] = float(np.exp(bc / sd * (simv[top].mean() - simv[low].mean())))
    if (simv > 0).sum() > 10:
        dfs = df[df.similarity > 0].copy()
        c2, c3 = np.quantile(dfs.similarity.values, [.5, .75])
        dfs["top"] = (dfs.similarity > c3).astype(int)
        dfs["third"] = ((dfs.similarity > c2) & (dfs.similarity <= c3)).astype(int)
        dfs["low"] = (dfs.similarity <= c2).astype(int)
        fcs, _ = fit_single(dfs, af.FULL_COVS, True, None, "std", cfg)
        bcs = fcs["b"][fcs["info"]["sim"]["sim_col"]]; sds = fcs["info"]["sim"]["sim_sd"]
        out["cont_shared_full_per_0.1"] = float(np.exp(bcs / sds * 0.1)) if sds > 0 else np.nan
        fcst, must = fit_single(dfs, af.FULL_COVS, True, "top_third", None, cfg)
        out["top_coef_shared"] = sl.ratio_from_class_fit(fcst, must, dfs, "top_third").get("top_coef", np.nan)
    else:
        out["cont_shared_full_per_0.1"] = np.nan; out["top_coef_shared"] = np.nan
    return out, df


def six_dataset(wn):
    U, rows = sg.rows_for(wn, 3, set())
    sim = np.array([r["sim"] for r in rows]); y = np.array([r["y"] for r in rows])
    off = np.array([r["off"] for r in rows])
    q2, q3 = sg.q2, sg.q3
    pos = sim[sim > 0]
    cuts = np.quantile(pos, [.5, .75, .9, .95, .99])
    low = sim <= q2; top = sim > q3; third = (sim > q2) & (sim <= q3)
    out = dict(dataset=f"six_genome:{wn}", genome="six_genome", config=f"{wn}_main_m3", n_pairs=len(rows),
               n_contacts=float(y.sum()), q50=float(q2), q75=float(q3),
               mean_sim_low=float(sim[low].mean()), mean_sim_third=float(sim[third].mean()),
               mean_sim_top=float(sim[top].mean()),
               spearman_all=float(spearmanr(sim, y)[0]),
               spearman_shared=float(spearmanr(sim[sim > 0], y[sim > 0])[0]) if (sim > 0).sum() > 3 else np.nan)
    m_full = sg.fit_variant(rows, U, "full", True, "top_third")
    m_noarm = sg.fit_variant(rows, U, "full", False, "top_third")
    out["top_coef"] = m_full["top_coef"]; out["third_coef"] = m_full["third_coef"]
    out["top_coef_noarm"] = m_noarm["top_coef"]
    for tag, arm_e in (("full", True), ("noarm", False)):
        mc = sg.fit_variant(rows, U, "full", arm_e, None, sim_mode="std")
        bc = mc["b"][mc["sim_info"]["sim_col"]]; sd = mc["sim_info"]["sim_sd"]
        out[f"cont_{tag}_per_sd"] = mc["sim_per_sd"]
        out[f"cont_{tag}_per_0.1"] = mc["sim_per_0.1"]
        out[f"cont_{tag}_top_vs_low_at_mean"] = float(np.exp(bc / sd * (sim[top].mean() - sim[low].mean())))
    # shared-only
    rows_s = [r for r in rows if r["sim"] > 0]
    U_s, _ = sg.rows_for(wn, 3, set(), shared_only=True) if False else (U, rows_s)
    # rows_for cannot filter shared; use rows_s subset directly
    # design + fit manually using sg.design on rows_s
    X, ys, offs, top_s, mid_s, sim_s, si = sg.design(rows_s, U, cov_mode="full", arm_effects=True, class_mode=None, sim_mode="std")
    bf = sg.fit_glm(X, ys, offs)
    bcs = bf["b"][si["sim_col"]]; sds = si["sim_sd"]
    out["cont_shared_full_per_0.1"] = float(np.exp(bcs / sds * 0.1)) if sds > 0 else np.nan
    # top/third classes recomputed among shared pairs
    c2, c3 = np.quantile(sim_s, [.5, .75])
    Xt, yt, offt, topt, midt, _, sit = sg.design(rows_s, U, cov_mode="full", arm_effects=True, class_mode="top_third")
    # design() uses global qcuts; build custom top/mid by replacing last 2 columns
    Xt = Xt.copy(); Xt[:, -2] = (sim_s > c3).astype(float); Xt[:, -1] = ((sim_s > c2) & (sim_s <= c3)).astype(float)
    bt = sg.fit_glm(Xt, yt, offt)
    out["top_coef_shared"] = float(np.exp(bt["b"][-2]))
    return out, rows, U, sim, y, off, cuts


def bin_table_single(genome, cfg, q2, q3):
    D, _ = sl.load_dist(); comm = sl.load_communities(); meta = sl.arm_metadata(genome)
    df = sl.pair_frame(genome, cfg, f"{MAT}/{genome}_{cfg}.tsv", D, comm, meta, (q2, q3))
    simv = df.similarity.values; y = df.contact.values
    pos = simv[simv > 0]
    cuts = [0] + list(np.quantile(pos, [.5, .75, .9, .95, .99])) + [np.inf]
    labels = ["zero"] + [f"q{int(a*100)}_q{int(b*100)}" if np.isfinite(b) else "q99_plus"
                         for a, b in zip([0, .5, .75, .9, .95, .99], [.5, .75, .9, .95, .99, 1.0])]
    # implementation: zero separate, then positive bins
    masks = [simv == 0]
    for lo, hi in zip(cuts[1:-1], cuts[2:]):
        masks.append((simv > lo) & (simv <= hi) if np.isfinite(hi) else (simv > lo))
    rows = []
    # reference = low (<=q50 including zero) for model indicators
    ref = simv <= q2
    X, names, info = sl.build_design(df, covs=af.FULL_COVS, arm_effects=True, class_mode=None)
    # append bin indicators for positive bins above q50 (three bins q50-q75, q75-q90, q90-q99? and >q99)
    bins = [("q50_q75", (simv > q2) & (simv <= q3)),
            ("q75_q90", (simv > cuts[3]) & (simv <= cuts[4])),
            ("q90_q95", (simv > cuts[4]) & (simv <= cuts[5])),
            ("q95_q99", (simv > cuts[5]) & (simv <= cuts[6])),
            ("q99_plus", simv > cuts[6])]
    # fix cuts indexing: cuts = [0, q50, q75, q90, q95, q99, inf]
    bins = [("q50_q75", (simv > cuts[1]) & (simv <= cuts[2])),
            ("q75_q90", (simv > cuts[2]) & (simv <= cuts[3])),
            ("q90_q95", (simv > cuts[3]) & (simv <= cuts[4])),
            ("q95_q99", (simv > cuts[4]) & (simv <= cuts[5])),
            ("q99_plus", simv > cuts[5])]
    Xb = np.column_stack([X] + [m.astype(float) for _, m in bins])
    off = np.zeros(len(df)) if af.offset_type_for(cfg) == "none" else np.log(df.n_ends_a.values * df.n_ends_b.values)
    bfit = sl.glm_poisson(Xb, y, off=off, ridge=1e-3)
    for lab, m in [("low_or_zero", ref)] + [(lab, m) for lab, m in bins]:
        rows.append(dict(dataset=f"{genome}:{cfg}", genome=genome, config=cfg, bin=lab,
                         n=int(m.sum()), contact_sum=float(y[m].sum()),
                         mean_contact=float(y[m].mean()) if m.sum() else np.nan,
                         mean_similarity=float(simv[m].mean()) if m.sum() else np.nan))
    # coefficients
    for j, (lab, m) in enumerate(bins):
        for r in rows:
            if r["bin"] == lab:
                r["poisson_coef_vs_low"] = float(np.exp(bfit["b"][X.shape[1] + j]))
    return rows


def main():
    cont_rows = []; bin_rows = []; six_stats = []
    # six-genome datasets
    for wn in ("0-100kb", "100-600kb"):
        out, rows, U, sim, y, off, cuts = six_dataset(wn)
        # pooled arm-pair matrix stats: sum counts over six genomes
        acc = collections.defaultdict(lambda: [0.0, 0.0, None, None])
        for r in rows:
            k = tuple(sorted((r["a"], r["b"])))
            acc[k][0] += r["y"]; acc[k][1] += np.exp(r["off"])
            acc[k][2] = r["sim"]
            acc[k][3] = k
        arms = sorted(set(a for ab in acc for a in ab))
        A = np.array([k[0] for k in acc]); B = np.array([k[1] for k in acc])
        ysum = np.array([v[0] for v in acc.values()]); simv = np.array([v[2] for v in acc.values()])
        comm = sl.load_communities()
        same = np.array([comm.get(a) == comm.get(b) and comm.get(a) is not None for a, b in zip(A, B)])
        BW = float(ysum[~same].mean() / ysum[same].mean()) if same.sum() and ysum[same].mean() > 0 else np.nan
        # mean rho over six genomes and rho on summed matrix
        per_rho = []
        for g in sg.GEN:
            idx = [r["gi"] == sg.GEN.index(g) for r in rows]
            per_rho.append(spearmanr(sim[idx], y[idx])[0])
        six_stats.append(dict(window=wn, n_rows=len(rows), n_arm_pairs=len(acc),
                              mantel_rho_pooled=float(spearmanr(simv, ysum)[0]),
                              mantel_rho_mean_six=float(np.mean(per_rho)),
                              BW_pooled=BW, n_within=int(same.sum()), n_between=int((~same).sum())))
        cont_rows.append(out)
        # similarity bins from six-genome rows
        pos = sim[sim > 0]
        cuts6 = [0] + list(np.quantile(pos, [.5, .75, .9, .95, .99])) + [np.inf]
        binmasks = [("zero", sim == 0), ("q0_q50", (sim > 0) & (sim <= cuts6[1])),
                    ("q50_q75", (sim > cuts6[1]) & (sim <= cuts6[2])),
                    ("q75_q90", (sim > cuts6[2]) & (sim <= cuts6[3])),
                    ("q90_q95", (sim > cuts6[3]) & (sim <= cuts6[4])),
                    ("q95_q99", (sim > cuts6[4]) & (sim <= cuts6[5])),
                    ("q99_plus", sim > cuts6[5])]
        # full model with bin indicators (reference q0_q50), using sg.design no classes
        X, yy, offv, top, mid, simarr, si = sg.design(rows, U, cov_mode="full", arm_effects=True, class_mode=None)
        ref = binmasks[1][1]
        ind_cols = [m for lab, m in binmasks if lab not in ("zero", "q0_q50")]
        Xb = np.column_stack([X] + [m.astype(float) for m in ind_cols])
        bfit = sg.fit_glm(Xb, yy, offv)
        coefs = {lab: float(np.exp(bfit["b"][X.shape[1] + j])) for j, (lab, _) in enumerate([(l, m) for l, m in binmasks if l not in ("zero", "q0_q50")])}
        coefs["zero_vs_q0_q50"] = float(np.exp(bfit["b"][X.shape[1] + 0] * 0)) if False else None
        # crude and model bin rows
        for lab, m in binmasks:
            r = dict(dataset=f"six_genome:{wn}", genome="six_genome", config=f"{wn}_main_m3", bin=lab,
                     n=int(m.sum()), contact_sum=float(y[m].sum()),
                     exposure_sum=float(np.exp(off[m]).sum()),
                     crude_contact_per_exposure=float(y[m].sum() / max(np.exp(off[m]).sum(), 1e-300)),
                     mean_similarity=float(sim[m].mean()) if m.sum() else np.nan)
            if lab in coefs and coefs[lab] is not None:
                r["poisson_coef_vs_q0_q50"] = coefs[lab]
            bin_rows.append(r)
    # pub50_all single
    for genome in ("CHM13", "HG002"):
        out2, df = single_dataset(genome, "pub50_all")
        cont_rows.append(out2)
        bin_rows += bin_table_single(genome, "pub50_all", out2["q50"], out2["q75"])
        out3, df3 = single_dataset(genome, "exclean_m3")
        # avoid duplicating cont row already added
        if not any(r["dataset"] == f"{genome}:exclean_m3" for r in cont_rows):
            cont_rows.append(out3)
        bin_rows += bin_table_single(genome, "exclean_m3", out3["q50"], out3["q75"])
    pd.DataFrame(cont_rows).to_csv(f"{OUT}/continuous_vs_categorical.tsv", sep="\t", index=False)
    pd.DataFrame(bin_rows).to_csv(f"{OUT}/similarity_bins.tsv", sep="\t", index=False)
    pd.DataFrame(six_stats).to_csv(f"{OUT}/six_matrix_stats.tsv", sep="\t", index=False)
    print("wrote continuous/bins/six stats")


if __name__ == "__main__":
    main()
