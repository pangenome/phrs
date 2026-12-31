#!/usr/bin/env python3
"""Lane D: what the per-arm effects absorb, covariate conditioning, and the
arm-propensity/confounding question.

Outputs:
  tables/arm_effect_diagnostics.tsv   per-genome key configs: arm effect vs propensity/similarity/
                                      covariates correlations; joint vs dissimilar vs no-class fits
  tables/covariate_sequence.tsv       sequential adjustment of the similarity effect for key matrices
                                      (Mantel partial and Poisson top-class coefficient)
  tables/six_arm_effect_diagnostics.tsv  six-genome arm effects vs unique similar partners etc.
  tables/community_model.tsv          Poisson with community fixed effects instead of/with arm effects
"""
import collections, csv, itertools, math, os, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_lib as sl
import analyze_flanks as af
import six_genome_poisson as sg

ROOT = "/home/erikg/phrs"
OUT = f"{ROOT}/reconciliation/lanes/D/tables"
MAT = f"{OUT}/matrices"
KEY = ["pub50_all", "ex_m3", "exclean_all", "exclean_m3", "cnt_0-100kb_main_m3"]


def arm_properties(df, meta, q3):
    arms = sorted(set(df.arm_a) | set(df.arm_b))
    deg = collections.Counter(); sumsim = collections.Counter(); ntop = collections.Counter(); nshared = collections.Counter()
    for a, b, y, s in zip(df.arm_a, df.arm_b, df.contact, df.similarity):
        deg[a] += y; deg[b] += y
        sumsim[a] += s; sumsim[b] += s
        if s > q3:
            ntop[a] += 1; ntop[b] += 1
        if s > 0:
            nshared[a] += 1; nshared[b] += 1
    rows = []
    for a in arms:
        m = meta.get(a, {})
        rows.append(dict(arm=a, degree=deg[a], log_degree=math.log10(deg[a]) if deg[a] > 0 else np.nan,
                         sum_similarity=sumsim[a], n_top_partners=ntop[a], n_shared_partners=nshared[a],
                         mean_similarity=sumsim[a] / max(len(arms) - 1, 1),
                         kind=m.get("kind"), compartment=m.get("compartment"), alu=m.get("alu"), l1=m.get("l1"),
                         chrom_size=m.get("chrom_size"), phr_len=m.get("phr_len"), n_ends=m.get("n_ends")))
    return pd.DataFrame(rows)


def fit_arm_effect_models(df, cfg):
    off = af.offset_type_for(cfg)
    fit_j, mu_j = sl.fit_and_predict(df, covs=af.FULL_COVS, arm_effects=True, class_mode="top_third", offset_type=off)
    fit_nc, _ = sl.fit_and_predict(df, covs=af.FULL_COVS, arm_effects=True, class_mode=None, offset_type=off)
    fit_d, mu_d = sl.fit_and_predict(df, covs=af.FULL_COVS, arm_effects=True, class_mode="top_third",
                                     offset_type=off, low_only=True)
    fit_na, mu_na = sl.fit_and_predict(df, covs=af.FULL_COVS, arm_effects=False, class_mode="top_third", offset_type=off)
    fit_ne, mu_ne = sl.fit_and_predict(df, covs=(), arm_effects=False, class_mode="top_third", offset_type=off)
    fj = sl.extract_arm_effects(fit_j, df)
    fn = sl.extract_arm_effects(fit_nc, df)
    fd = sl.extract_arm_effects(fit_d, df)
    return dict(joint=fj, noclass=fn, dissimilar=fd,
                top_joint=sl.ratio_from_class_fit(fit_j, mu_j, df, "top_third").get("top_coef", np.nan),
                top_noarm=sl.ratio_from_class_fit(fit_na, mu_na, df, "top_third").get("top_coef", np.nan),
                top_neither=sl.ratio_from_class_fit(fit_ne, mu_ne, df, "top_third").get("top_coef", np.nan),
                top_dissimilar=sl.ratio_from_class_fit(fit_d, mu_d, df, "top_third").get("top_ratio", np.nan),
                fit_j=fit_j, fit_na=fit_na, fit_d=fit_d)


def corr_table(genome, cfg, df, meta, q3, fits, prop_df=None):
    props = arm_properties(df, meta, q3)
    if prop_df is not None:
        # use donor propensity instead of own matrix degree
        donor = prop_df.set_index("arm")
        props["degree_donor"] = props["arm"].map(donor["degree"])
        props["log_degree_donor"] = np.log10(props["degree_donor"].replace(0, np.nan))
    rows = []
    for ef_name, es in (("joint", fits["joint"]), ("noclass", fits["noclass"]), ("dissimilar", fits["dissimilar"])):
        props[ef_name] = props["arm"].map(es)
        for col in ("log_degree", "degree", "sum_similarity", "n_top_partners", "n_shared_partners",
                    "mean_similarity", "compartment", "alu", "l1", "chrom_size", "phr_len"):
            v = props[col].astype(float).values; e = props[ef_name].astype(float).values
            m = np.isfinite(v) & np.isfinite(e)
            rho = float(spearmanr(v[m], e[m])[0]) if m.sum() >= 5 and np.std(v[m]) > 0 else np.nan
            rows.append(dict(genome=genome, config=cfg, effect=ef_name, variable=col, spearman_rho=rho, n=int(m.sum())))
    return props, rows


def covariate_sequence(df, genome, cfg):
    """Sequential partial Mantel and Poisson top coefficients."""
    sets = [
        ("none", []),
        ("arm_type", ["same_type", "acro_count", "sex_count"]),
        ("size_phr", ["same_type", "acro_count", "sex_count", "sum_log_phr_len",
                      "sum_log_chrom_size", "abs_log_chrom_size"]),
        ("paper_cov", af.PART_PAPER),
        ("paper+armcov", af.PART_ARMC),
    ]
    out = []
    off = af.offset_type_for(cfg)
    for name, covs in sets:
        pm = sl.partial_mantel(df, covs, nperm=0) if covs else dict(partial_rho=float(spearmanr(df.similarity, df.contact)[0]), n=len(df))
        dd = df.dropna(subset=covs).copy() if covs else df.copy()
        fit, mu = sl.fit_and_predict(dd, covs=covs, arm_effects=False, class_mode="top_third", offset_type=off)
        top = sl.ratio_from_class_fit(fit, mu, dd, "top_third").get("top_coef", np.nan)
        out.append(dict(genome=genome, config=cfg, adjustment=name, n_covariates=len(covs),
                        n_rows_pois=len(dd), partial_mantel_rho=pm["partial_rho"], pois_top_coef_noarm=top))
    # + same-matrix degree and leave-one-pair-out degree (endogenous propensity)
    arms = sorted(set(df.arm_a) | set(df.arm_b))
    d = df.copy()
    deg = {a: 0.0 for a in arms}
    for a, b, y in zip(d.arm_a, d.arm_b, d.contact):
        deg[a] += y; deg[b] += y
    d["deg_loo_a"] = [max(deg[a] - y, 0.0) for a, y in zip(d.arm_a, d.contact)]
    d["deg_loo_b"] = [max(deg[b] - y, 0.0) for a, y in zip(d.arm_b, d.contact)]
    d["log_prop_loo_sum"] = np.where((d.deg_loo_a > 0) & (d.deg_loo_b > 0),
                                     np.log10(d.deg_loo_a) + np.log10(d.deg_loo_b), np.nan)
    if d.log_prop_loo_sum.notna().sum() > 10:
        pm = sl.partial_mantel(d, af.PART_PAPER + ["log_prop_loo_sum"], nperm=0)
        dd = d.dropna(subset=["log_prop_loo_sum"]).copy()
        fit, mu = sl.fit_and_predict(dd, covs=af.FULL_COVS + ["log_prop_loo_sum"], arm_effects=False,
                                     class_mode="top_third", offset_type=off)
        top = sl.ratio_from_class_fit(fit, mu, dd, "top_third").get("top_coef", np.nan)
        out.append(dict(genome=genome, config=cfg, adjustment="paper+log_prop_loo", n_covariates=len(af.PART_PAPER) + 1,
                        n_rows_pois=len(dd), partial_mantel_rho=pm["partial_rho"], pois_top_coef_noarm=top))
    return out


def donor_propensity(df_target, donor_cfg, meta):
    pth = f"{MAT}/{df_target.genome.iloc[0]}_{donor_cfg}.tsv"
    if not os.path.exists(pth):
        return None
    D, _ = sl.load_dist()
    comm = sl.load_communities()
    q = sl.global_class_cuts(D)
    dd = sl.pair_frame(df_target.genome.iloc[0], donor_cfg, pth, D, comm, meta, q)
    deg = collections.Counter()
    for a, b, y in zip(dd.arm_a, dd.arm_b, dd.contact):
        deg[a] += y; deg[b] += y
    return pd.DataFrame([dict(arm=a, degree=v, log_degree=math.log10(v) if v > 0 else np.nan) for a, v in deg.items()])


def community_model(df, genome, cfg, covs, arm_effects=True, community_effects=False, class_mode="top_third"):
    """Fit Poisson with optional community dummies (instead of arm effects) plus classes."""
    d = df.copy()
    off = af.offset_type_for(cfg)
    n = len(d)
    arm_names = sorted(set(d.arm_a) | set(d.arm_b))
    comm = sl.load_communities()
    cols = [np.ones(n)]; names = ["intercept"]
    # covariates through stats_lib build_design (reuse)
    X0, names0, info0 = sl.build_design(d, covs=covs, arm_effects=False, class_mode=class_mode)
    blocks = [X0]; names = list(names0)
    if arm_effects:
        # arm effect difference relative to dropped reference
        deg = {a: 0.0 for a in arm_names}
        for a, b, y in zip(d.arm_a, d.arm_b, d.contact):
            deg[a] += y; deg[b] += y
        ref = max(arm_names, key=lambda a: deg[a])
        for a in arm_names:
            if a == ref: continue
            blocks.append(((d.arm_a.values == a).astype(float) + (d.arm_b.values == a).astype(float))[:, None])
            names.append("arm:" + a)
    if community_effects:
        cs = sorted({comm.get(a) for a in arm_names if comm.get(a) is not None})
        refc = cs[0]
        for c in cs[1:]:
            blocks.append(((np.array([comm.get(a) for a in d.arm_a]) == c).astype(float) +
                           (np.array([comm.get(a) for a in d.arm_b]) == c).astype(float))[:, None])
            names.append("comm:" + c)
    X = np.hstack(blocks)
    if off == "none":
        offv = np.zeros(n)
    else:
        offv = np.log(d.n_ends_a.values * d.n_ends_b.values)
    fit = sl.glm_poisson(X, d.contact.values, off=offv, ridge=1e-3)
    model_name = ("arm" if arm_effects else "") + ("+comm" if community_effects else "")
    if not model_name:
        model_name = "noarm"
    out = dict(genome=genome, config=cfg, model=model_name, n_rows=n, n_arms=len(arm_names), converged=int(fit["converged"]))
    # class coefficient positions from X0 names (top, third)
    if "top" in names:
        out["top_coef"] = float(np.exp(fit["b"][names.index("top")]))
    if "third" in names:
        out["third_coef"] = float(np.exp(fit["b"][names.index("third")]))
    return out


def main():
    D, Dall = sl.load_dist(); comm = sl.load_communities(); qcuts = sl.global_class_cuts(D)
    all_arm_rows = []; seq_rows = []; comm_rows = []
    for genome in ("CHM13", "HG002"):
        meta = sl.arm_metadata(genome)
        for cfg in KEY:
            p = f"{MAT}/{genome}_{cfg}.tsv"
            if not os.path.exists(p): continue
            df = sl.pair_frame(genome, cfg, p, D, comm, meta, qcuts)
            fits = fit_arm_effect_models(df, cfg)
            props, rows = corr_table(genome, cfg, df, meta, qcuts[1], fits)
            # joint vs dissimilar / no-class correlations across arms
            e = props.set_index("arm")
            for label, a, b in (("joint_vs_dissimilar", "joint", "dissimilar"), ("joint_vs_noclass", "joint", "noclass")):
                v = e[[a, b]].dropna()
                if len(v) >= 5:
                    rows.append(dict(genome=genome, config=cfg, effect=label, variable="arm_effect_spearman",
                                     spearman_rho=float(spearmanr(v[a], v[b])[0]), n=len(v)))
                    rows.append(dict(genome=genome, config=cfg, effect=label, variable="arm_effect_pearson",
                                     spearman_rho=float(np.corrcoef(v[a], v[b])[0, 1]), n=len(v)))
            for label, col in (("joint_sd", "joint"), ("dissimilar_sd", "dissimilar"), ("noclass_sd", "noclass")):
                rows.append(dict(genome=genome, config=cfg, effect=label, variable="sd_arm_effect",
                                 spearman_rho=float(props[col].std()), n=len(props)))
            all_arm_rows += rows
            seq_rows += covariate_sequence(df, genome, cfg)
            for name, kw in (("full_cov_noarm", dict(covs=af.FULL_COVS, arm_effects=False, community_effects=False)),
                             ("full_cov_arm", dict(covs=af.FULL_COVS, arm_effects=True, community_effects=False)),
                             ("full_cov_comm", dict(covs=af.FULL_COVS, arm_effects=False, community_effects=True)),
                             ("full_cov_arm_comm", dict(covs=af.FULL_COVS, arm_effects=True, community_effects=True))):
                comm_rows.append(community_model(df, genome, cfg, **kw))
            # donor propensity partial test (for exclean_m3)
            if cfg == "exclean_m3":
                for donor_cfg in ("exclean_all", "pub50_all"):
                    dp = donor_propensity(df, donor_cfg, meta)
                    if dp is not None:
                        d = df.copy()
                        degd = dict(zip(dp.arm, dp.degree))
                        d["donor_prop_a"] = [max(degd.get(a, 0.0), 0.0) for a in d.arm_a]
                        d["donor_prop_b"] = [max(degd.get(b, 0.0), 0.0) for b in d.arm_b]
                        d["log_donor_prop_sum"] = np.where((d.donor_prop_a > 0) & (d.donor_prop_b > 0),
                                                           np.log10(d.donor_prop_a) + np.log10(d.donor_prop_b), np.nan)
                        if d.log_donor_prop_sum.notna().sum() > 10:
                            pm = sl.partial_mantel(d, af.PART_PAPER + ["log_donor_prop_sum"], nperm=0)
                            dd = d.dropna(subset=["log_donor_prop_sum"]).copy()
                            fit, mu = sl.fit_and_predict(dd, covs=af.FULL_COVS + ["log_donor_prop_sum"],
                                                         arm_effects=False, class_mode="top_third",
                                                         offset_type=af.offset_type_for(cfg))
                            top = sl.ratio_from_class_fit(fit, mu, dd, "top_third").get("top_coef", np.nan)
                            seq_rows.append(dict(genome=genome, config=cfg, adjustment=f"paper+donor_prop_{donor_cfg}",
                                                 n_covariates=len(af.PART_PAPER) + 1, n_rows_pois=len(dd),
                                                 partial_mantel_rho=pm["partial_rho"], pois_top_coef_noarm=top))
            print("arm effects", genome, cfg, "done", flush=True)
    pd.DataFrame(all_arm_rows).to_csv(f"{OUT}/arm_effect_diagnostics.tsv", sep="\t", index=False)
    pd.DataFrame(seq_rows).to_csv(f"{OUT}/covariate_sequence.tsv", sep="\t", index=False)
    pd.DataFrame(comm_rows).to_csv(f"{OUT}/community_model.tsv", sep="\t", index=False)

    # six-genome arm effect diagnostics and community/arm models
    six_rows = []
    six_comm = []
    for wn in ("0-100kb", "100-600kb"):
        U, rows = sg.rows_for(wn, 3, set())
        # full model and dissimilar model with fb covs and full covs
        m_full = sg.fit_variant(rows, U, "full", True, "top_third")
        m_diss = sg.fit_variant(rows, U, "full", True, "top_third", low_only=True)
        m_noclass = None
        X, y, off, top, mid, sim, si = sg.design(rows, U, cov_mode="full", arm_effects=True, class_mode=None)
        m_noclass = sg.fit_glm(X, y, off)
        def extract(b, ncov):
            nG = len(sg.GEN); nZ = nG * len(U)
            return b[nG + nG * ncov:nG + nG * ncov + nZ].reshape(nG, len(U))
        jf = extract(m_full["b"], 8); jf_fb = extract(sg.fit_variant(rows, U, "fb", True, "top_third")["b"], 3)
        dis = extract(m_diss["b"], 8); ncl = extract(m_noclass["b"], 8)
        # unique partner arm top count and sum similarity
        nt = collections.Counter(); ss = collections.Counter(); deg = collections.Counter()
        for r in rows:
            deg[r["a"]] += r["y"]; deg[r["b"]] += r["y"]
            if r["sim"] > sg.q3:
                nt[r["a"]] += 1; nt[r["b"]] += 1
            ss[r["a"]] += r["sim"]; ss[r["b"]] += r["sim"]
        # per-arm average across genomes (only genomes present)
        def avg_effect(mat, a):
            i = U.index(a)
            vals = []
            for gi, g in enumerate(sg.GEN):
                if any(r["gi"] == gi and (r["a"] == a or r["b"] == a) for r in rows):
                    vals.append(mat[gi, i])
            return float(np.mean(vals)) if vals else np.nan
        prop_rows = []
        for a in U:
            prop_rows.append(dict(arm=a, effect_joint=avg_effect(jf, a), effect_joint_fb=avg_effect(jf_fb, a),
                                  effect_dissimilar=avg_effect(dis, a), effect_noclass=avg_effect(ncl, a),
                                  n_top_partners=nt[a], sum_similarity=ss[a], degree=deg[a],
                                  kind=sl.arm_metadata("CHM13").get(a, {}).get("kind")))
        pp = pd.DataFrame(prop_rows)
        for col in ("n_top_partners", "sum_similarity", "degree"):
            for ef in ("effect_joint", "effect_joint_fb", "effect_dissimilar", "effect_noclass"):
                q = pp[[col, ef]].dropna()
                six_rows.append(dict(window=wn, effect=ef, variable=col,
                                     spearman_rho=float(spearmanr(q[col], q[ef])[0]) if len(q) >= 5 else np.nan,
                                     pearson_rho=float(np.corrcoef(q[col], q[ef])[0, 1]) if len(q) >= 5 else np.nan,
                                     n=len(q)))
                qz = pp[[col, ef]].copy(); qz[ef] = qz[ef].fillna(0.0)
                six_rows.append(dict(window=wn, effect=ef, variable=col + "_zeros_imputed",
                                     spearman_rho=float(spearmanr(qz[col], qz[ef])[0]) if len(qz) >= 5 else np.nan,
                                     pearson_rho=float(np.corrcoef(qz[col], qz[ef])[0, 1]) if len(qz) >= 5 else np.nan,
                                     n=len(qz)))
        six_rows.append(dict(window=wn, effect="joint_vs_dissimilar", variable="pearson",
                             spearman_rho=float(np.corrcoef(pp.effect_joint, pp.effect_dissimilar)[0, 1]), n=len(pp)))
        six_rows.append(dict(window=wn, effect="joint_vs_noclass", variable="pearson",
                             spearman_rho=float(np.corrcoef(pp.effect_joint, pp.effect_noclass)[0, 1]), n=len(pp)))
        pp.to_csv(f"{OUT}/six_arm_effect_props_{wn}.tsv", sep="\t", index=False)
        # community model on six-genome rows
        def six_community(arm_effects, community_effects, cov_mode="full"):
            n = len(rows); gi = np.array([r["gi"] for r in rows])
            X0, _y0, _off0, _top0, _mid0, _sim0, _si0 = sg.design(rows, U, cov_mode=cov_mode, arm_effects=arm_effects, class_mode="top_third")
            # class columns are the last two before community dummies
            top_idx = X0.shape[1] - 2
            third_idx = X0.shape[1] - 1
            blocks = [X0]
            nms = ["top" if i == top_idx else "third" if i == third_idx else f"c{i}" for i in range(X0.shape[1])]
            if community_effects:
                # per-genome community dummies difference relative to first community
                comms = sorted(set(sg.COMM.get(a) for a in U if sg.COMM.get(a) is not None))
                ref = comms[0]
                for c in comms[1:]:
                    col = np.array([float(sg.COMM.get(r["a"]) == c) + float(sg.COMM.get(r["b"]) == c) for r in rows])
                    # per genome separate? use same effect across genomes for simplicity, plus genome intercepts
                    blocks.append(col[:, None]); nms.append("comm:" + c)
            X = np.hstack(blocks)
            bfit = sg.fit_glm(X, y, off)
            return X, bfit, nms
        # Using shared community effects across genomes (parsimonious)
        _, bfit, nms = six_community(True, True)
        six_comm.append(dict(window=wn, model="arm+community_full", top_coef=float(np.exp(bfit["b"][nms.index("top")])),
                             n_rows=len(rows)))
        _, bfit2, nms2 = six_community(False, True)
        six_comm.append(dict(window=wn, model="community_only_full", top_coef=float(np.exp(bfit2["b"][nms2.index("top")])),
                             n_rows=len(rows)))
    pd.DataFrame(six_rows).to_csv(f"{OUT}/six_arm_effect_diagnostics.tsv", sep="\t", index=False)
    pd.DataFrame(six_comm).to_csv(f"{OUT}/six_community_model.tsv", sep="\t", index=False)
    print("wrote arm effect / covariate / community tables")


if __name__ == "__main__":
    main()
