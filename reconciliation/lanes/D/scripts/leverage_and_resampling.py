#!/usr/bin/env python3
"""Lane D: leverage, leave-one-out, and arm-kind permutation / bootstrap for the
flank statistics.

Outputs:
  tables/leave_one_out.tsv       leave-one-arm / chromosome / community out for
                                 Mantel rho, B/W and (key configs) Poisson top coefficient
  tables/arm_leverage.tsv        per-arm Mantel rank contribution share and Poisson Cook D
  tables/pair_influence.tsv      pair-level influence (rank contribution, Pearson residual, Cook D)
  tables/six_poisson_bootstrap.tsv   six-genome arm bootstrap of full/noarm Poisson ratio
  tables/six_perm_kind.tsv       six-genome permutation of similarity within arm kinds
  tables/six_leave_chrom.tsv     six-genome leave-one-chromosome-out
  tables/six_pair_influence.tsv  six-genome pair-level residual / Cook D
"""
import collections, itertools, math, os, sys, time
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_lib as sl
import analyze_flanks as af
import six_genome_poisson as sg

ROOT = "/home/erikg/phrs"
OUT = f"{ROOT}/reconciliation/lanes/D/tables"
MAT = f"{OUT}/matrices"
POIS_LOO = {"pub50_all", "ex_m3", "exclean_all", "exclean_m3", "cnt_0-100kb_main_m3"}
SEED = 20261236


def bw_val(df):
    c = df.contact.values; same = df.same_community.values.astype(bool)
    w, b = c[same], c[~same]
    if len(w) == 0 or w.mean() <= 0:
        return np.nan
    return float(b.mean() / w.mean())


def mantel_val(df):
    if len(df) < 4 or np.std(df.similarity) == 0 or np.std(df.contact) == 0:
        return np.nan
    return float(spearmanr(df.similarity, df.contact)[0])


def pois_top(df, cfg, arm_effects=True):
    off = af.offset_type_for(cfg)
    fit, mu = sl.fit_and_predict(df, covs=af.FULL_COVS, arm_effects=arm_effects,
                                 class_mode="top_third", offset_type=off)
    return float(sl.ratio_from_class_fit(fit, mu, df, "top_third").get("top_coef", np.nan)), fit


def compute_poisson_influence(df, cfg):
    """Pearson residual, leverage and approximate Cook's D for the full joint model."""
    off = af.offset_type_for(cfg)
    fit, mu = sl.fit_and_predict(df, covs=af.FULL_COVS, arm_effects=True, class_mode="top_third", offset_type=off)
    X = fit["X_full"]; y = df.contact.values; mu = np.maximum(mu, 1e-300)
    # work on the response scale used inside glm_poisson so Pearson residuals/Cook D
    # are not artefacts of the arbitrary density scale
    sc = fit["scale"] if fit.get("scale", 0) > 0 else 1.0
    ys = y / sc; mus = mu / sc
    H = (X * mus[:, None]).T @ X + 1e-3 * np.eye(X.shape[1])
    try:
        Hinv = np.linalg.inv(H)
    except np.linalg.LinAlgError:
        Hinv = np.linalg.pinv(H)
    h = mus * np.einsum("ij,jk,ik->i", X, Hinv, X)
    h = np.clip(h, 0, 0.999)
    r = (ys - mus) / np.sqrt(np.maximum(mus, 1e-300))
    p = X.shape[1]
    cook = (r ** 2) * h / (np.maximum(p * (1 - h) ** 2, 1e-12))
    return fit, mu, r, h, cook


def rank_contributions(df):
    s = rankdata(df.similarity.values); c = rankdata(df.contact.values)
    s = s - s.mean(); c = c - c.mean()
    denom = np.sqrt((s ** 2).sum() * (c ** 2).sum())
    contrib = s * c / denom if denom > 0 else np.zeros(len(df))
    return contrib


def main():
    D, Dall = sl.load_dist(); comm = sl.load_communities(); qcuts = sl.global_class_cuts(D)
    loo_rows = []; armlev_rows = []; pairinfl_rows = []
    for genome in ("CHM13", "HG002"):
        meta = sl.arm_metadata(genome)
        for cfg in af.CORE:
            p = f"{MAT}/{genome}_{cfg}.tsv"
            if not os.path.exists(p):
                continue
            df = sl.pair_frame(genome, cfg, p, D, comm, meta, qcuts)
            if len(df) < 10:
                continue
            arms = sorted(set(df.arm_a) | set(df.arm_b))
            chroms = sorted(set(df.chrom_a) | set(df.chrom_b))
            base_rho = mantel_val(df); base_bw = bw_val(df)
            do_pois = cfg in POIS_LOO
            base_pf = base_pn = np.nan
            if do_pois:
                base_pf, _ = pois_top(df, cfg, True)
                base_pn, _ = pois_top(df, cfg, False)
            # leave one arm
            for a in arms:
                d = df[(df.arm_a != a) & (df.arm_b != a)]
                if len(d) < 10:
                    continue
                r = mantel_val(d); bw = bw_val(d)
                row = dict(genome=genome, config=cfg, kind="arm", name=a, n_pairs=len(d),
                           mantel_base=base_rho, mantel_left=r, mantel_delta=r - base_rho,
                           BW_base=base_bw, BW_left=bw, BW_delta=bw - base_bw)
                if do_pois:
                    pf, _ = pois_top(d, cfg, True); pn, _ = pois_top(d, cfg, False)
                    row.update(pois_full_base=base_pf, pois_full_left=pf, pois_full_delta=pf - base_pf,
                               pois_noarm_base=base_pn, pois_noarm_left=pn, pois_noarm_delta=pn - base_pn)
                loo_rows.append(row)
            # leave one chromosome
            for ch in chroms:
                d = df[(df.chrom_a != ch) & (df.chrom_b != ch)]
                if len(d) < 10:
                    continue
                r = mantel_val(d); bw = bw_val(d)
                row = dict(genome=genome, config=cfg, kind="chromosome", name=ch, n_pairs=len(d),
                           mantel_base=base_rho, mantel_left=r, mantel_delta=r - base_rho,
                           BW_base=base_bw, BW_left=bw, BW_delta=bw - base_bw)
                if do_pois:
                    pf, _ = pois_top(d, cfg, True); pn, _ = pois_top(d, cfg, False)
                    row.update(pois_full_base=base_pf, pois_full_left=pf, pois_full_delta=pf - base_pf,
                               pois_noarm_base=base_pn, pois_noarm_left=pn, pois_noarm_delta=pn - base_pn)
                loo_rows.append(row)
            # leave one community (multi-arm or all)
            for cm in sorted(set(comm.values())):
                cm_arms = {a for a in arms if comm.get(a) == cm}
                if not cm_arms or len(cm_arms) == len(arms):
                    continue
                d = df[~df.arm_a.isin(cm_arms) & ~df.arm_b.isin(cm_arms)]
                if len(d) < 10:
                    continue
                r = mantel_val(d); bw = bw_val(d)
                row = dict(genome=genome, config=cfg, kind="community", name=cm, n_pairs=len(d),
                           mantel_base=base_rho, mantel_left=r, mantel_delta=r - base_rho,
                           BW_base=base_bw, BW_left=bw, BW_delta=bw - base_bw)
                if do_pois:
                    pf, _ = pois_top(d, cfg, True); pn, _ = pois_top(d, cfg, False)
                    row.update(pois_full_base=base_pf, pois_full_left=pf, pois_full_delta=pf - base_pf,
                               pois_noarm_base=base_pn, pois_noarm_left=pn, pois_noarm_delta=pn - base_pn)
                loo_rows.append(row)
            # pair-level influence and arm leverage
            contrib = rank_contributions(df)
            tot = contrib.sum()
            if do_pois:
                fit, mu, r, h, cook = compute_poisson_influence(df, cfg)
            else:
                r = np.full(len(df), np.nan); cook = np.full(len(df), np.nan)
            # arm aggregation
            agg = {a: dict(rank_share=0.0, cook_sum=0.0, cook_max=0.0, max_abs_resid=0.0) for a in arms}
            for k, (a, b) in enumerate(zip(df.arm_a, df.arm_b)):
                sh = contrib[k] / tot if tot != 0 else 0.0
                for x in (a, b):
                    agg[x]["rank_share"] += sh
                    if np.isfinite(cook[k]):
                        agg[x]["cook_sum"] += cook[k]; agg[x]["cook_max"] = max(agg[x]["cook_max"], cook[k])
                    if np.isfinite(r[k]):
                        agg[x]["max_abs_resid"] = max(agg[x]["max_abs_resid"], abs(r[k]))
            # attach leave-one-arm deltas
            arm_delta = {row["name"]: row for row in loo_rows
                         if row["genome"] == genome and row["config"] == cfg and row["kind"] == "arm"}
            for a in arms:
                row = dict(genome=genome, config=cfg, arm=a,
                           rank_contrib_share=float(agg[a]["rank_share"]),
                           poisson_cook_sum=float(agg[a]["cook_sum"]),
                           poisson_cook_max=float(agg[a]["cook_max"]),
                           poisson_max_abs_resid=float(agg[a]["max_abs_resid"]))
                if a in arm_delta:
                    row["loo_mantel_delta"] = arm_delta[a]["mantel_delta"]
                    row["loo_BW_delta"] = arm_delta[a]["BW_delta"]
                    if do_pois:
                        row["loo_pois_full_delta"] = arm_delta[a]["pois_full_delta"]
                        row["loo_pois_noarm_delta"] = arm_delta[a]["pois_noarm_delta"]
                armlev_rows.append(row)
            # top pair influence
            if do_pois:
                order = np.argsort(-cook)[:15]
                for k in order:
                    pairinfl_rows.append(dict(genome=genome, config=cfg,
                                              arm_a=df.arm_a.iloc[k], arm_b=df.arm_b.iloc[k],
                                              contact=float(df.contact.iloc[k]), similarity=float(df.similarity.iloc[k]),
                                              top=int(df.top.iloc[k]), third=int(df.third.iloc[k]),
                                              pearson_resid=float(r[k]), cook_d=float(cook[k]),
                                              rank_contrib_share=float(contrib[k] / tot if tot != 0 else 0.0)))
            print("loo/leverage", genome, cfg, "done", flush=True)
    pd.DataFrame(loo_rows).to_csv(f"{OUT}/leave_one_out.tsv", sep="\t", index=False)
    pd.DataFrame(armlev_rows).to_csv(f"{OUT}/arm_leverage.tsv", sep="\t", index=False)
    pd.DataFrame(pairinfl_rows).to_csv(f"{OUT}/pair_influence.tsv", sep="\t", index=False)

    # ---------------- six-genome: chromosome LOO, bootstrap, kind permutation, pair influence
    # leave one chromosome out
    chrom_rows = []
    for wn in ("0-100kb", "100-600kb"):
        U, rows = sg.rows_for(wn, 3, set())
        base_full = sg.fit_variant(rows, U, "full", True, "top_third")["top_coef"]
        base_fb = sg.fit_variant(rows, U, "fb", True, "top_third")["top_coef"]
        chroms = sorted({sl.chrom_of(a) for a in U})
        for ch in chroms:
            keep = {a for a in U if sl.chrom_of(a) != ch}
            rr = [r for r in rows if r["a"] in keep and r["b"] in keep]
            if len(rr) < 30:
                continue
            m1 = sg.fit_variant(rr, sorted(keep), "full", True, "top_third")
            m2 = sg.fit_variant(rr, sorted(keep), "fb", True, "top_third")
            chrom_rows.append(dict(window=wn, chromosome=ch, n_rows=len(rr),
                                   base_full=base_full, ratio_full=m1["top_coef"], delta_full=m1["top_coef"] - base_full,
                                   base_fb=base_fb, ratio_fb=m2["top_coef"], delta_fb=m2["top_coef"] - base_fb))
        print("six chrom loo", wn, "done", flush=True)
    pd.DataFrame(chrom_rows).to_csv(f"{OUT}/six_leave_chrom.tsv", sep="\t", index=False)

    # arm-resampling bootstrap of six-genome Poisson ratio (full fb and full cov; with/without arm effects)
    boot_rows = []
    for wn in ("0-100kb", "100-600kb"):
        U, rows = sg.rows_for(wn, 3, set())
        ui = {a: i for i, a in enumerate(U)}
        # prebuild design for fb joint and full joint and fb noarm
        X_fb, y, off, top, mid, sim, si_fb = sg.design(rows, U, cov_mode="fb", arm_effects=True, class_mode="top_third")
        X_full, _, _, _, _, _, si_full = sg.design(rows, U, cov_mode="full", arm_effects=True, class_mode="top_third")
        X_fb_na, _, _, _, _, _, si_fb_na = sg.design(rows, U, cov_mode="fb", arm_effects=False, class_mode="top_third")
        X_full_na, _, _, _, _, _, si_full_na = sg.design(rows, U, cov_mode="full", arm_effects=False, class_mode="top_third")
        rng = np.random.default_rng(SEED)
        rint = np.array([ui[r["a"]] for r in rows]); rjnt = np.array([ui[r["b"]] for r in rows])
        for t in range(100):
            c = np.bincount(rng.integers(len(U), size=len(U)), minlength=len(U)).astype(float)
            w = c[rint] * c[rjnt]
            if (w > 0).sum() < 50:
                continue
            out = dict(window=wn, draw=t)
            for lab, X, info in (("fb_joint", X_fb, si_fb), ("full_joint", X_full, si_full),
                                 ("fb_noarm", X_fb_na, si_fb_na), ("full_noarm", X_full_na, si_full_na)):
                b = sl.glm_poisson(X, y, off=off, w=w, ridge=1e-3)
                out[lab] = float(np.exp(b["b"][info["top_col"]]))
                out[lab + "_conv"] = int(b["converged"])
            boot_rows.append(out)
        print("six bootstrap", wn, "done", flush=True)
    pd.DataFrame(boot_rows).to_csv(f"{OUT}/six_poisson_bootstrap.tsv", sep="\t", index=False)

    # permutation of similarity within arm kinds (six-genome full joint model)
    perm_rows = []
    meta = sl.arm_metadata("CHM13")
    for wn in ("0-100kb", "100-600kb"):
        U, rows = sg.rows_for(wn, 3, set())
        # observed
        obs_full = sg.fit_variant(rows, U, "full", True, "top_third")["top_coef"]
        obs_fb = sg.fit_variant(rows, U, "fb", True, "top_third")["top_coef"]
        X_full, y, off, top0, mid0, sim0, si_full = sg.design(rows, U, cov_mode="full", arm_effects=True, class_mode="top_third")
        # build similarity matrix over U
        S = np.array([[sg.S.get((a, b), 0.0) for b in U] for a in U])
        kinds = collections.defaultdict(list)
        for i, a in enumerate(U):
            kinds[meta.get(a, {}).get("kind", "other")].append(i)
        groups = [v for v in kinds.values() if len(v) >= 2]
        ai = {a: i for i, a in enumerate(U)}
        I = np.array([ai[r["a"]] for r in rows]); J = np.array([ai[r["b"]] for r in rows])
        rng = np.random.default_rng(SEED + 1)
        for t in range(100):
            p = np.arange(len(U))
            for g in groups:
                p[g] = rng.permutation(g)
            sim_p = S[p[I], p[J]]
            top = (sim_p > sg.q3).astype(float); mid = ((sim_p > sg.q2) & (sim_p <= sg.q3)).astype(float)
            # replace last two columns of X_full (top, mid) with permuted indicators
            Xp = X_full.copy(); Xp[:, -2] = top; Xp[:, -1] = mid
            b = sl.glm_poisson(Xp, y, off=off, ridge=1e-3)
            perm_rows.append(dict(window=wn, draw=t, top_coef_full=float(np.exp(b["b"][-2])),
                                  n_top=int(top.sum()), n_third=int(mid.sum())))
        print("six kind perm", wn, "done", "obs", obs_full, flush=True)
        pd.DataFrame(perm_rows).to_csv(f"{OUT}/six_perm_kind.tsv", sep="\t", index=False)

    # six-genome pair influence for 0-100kb margin3 main full model
    pair_rows = []
    for wn in ("0-100kb", "100-600kb"):
        U, rows = sg.rows_for(wn, 3, set())
        X, y, off, top, mid, sim, si = sg.design(rows, U, cov_mode="full", arm_effects=True, class_mode="top_third")
        bfit = sl.glm_poisson(X, y, off=off, ridge=1e-3)
        mu = np.maximum(bfit["mu"], 1e-300)
        sc = bfit["scale"] if bfit.get("scale", 0) > 0 else 1.0
        ys = y / sc; mus = mu / sc
        H = (X * mus[:, None]).T @ X + 1e-3 * np.eye(X.shape[1])
        try:
            Hinv = np.linalg.inv(H)
        except np.linalg.LinAlgError:
            Hinv = np.linalg.pinv(H)
        h = np.clip(mus * np.einsum("ij,jk,ik->i", X, Hinv, X), 0, 0.999)
        r = (ys - mus) / np.sqrt(np.maximum(mus, 1e-300))
        p = X.shape[1]
        cook = (r ** 2) * h / np.maximum(p * (1 - h) ** 2, 1e-12)
        order = np.argsort(-np.abs(r))[:25]
        for k in order:
            row = rows[k]
            pair_rows.append(dict(window=wn, genome=row["g"], arm_a=row["a"], arm_b=row["b"],
                                  contacts=float(row["y"]), similarity=float(row["sim"]),
                                  top=int(top[k]), third=int(mid[k]), mu=float(mu[k]),
                                  pearson_resid=float(r[k]), cook_d=float(cook[k])))
        # arm-level cook sum and residual
        armsum = collections.defaultdict(lambda: [0.0, 0.0, 0])
        for k, row in enumerate(rows):
            for a in (row["a"], row["b"]):
                armsum[a][0] += float(cook[k]); armsum[a][1] = max(armsum[a][1], abs(float(r[k]))); armsum[a][2] += 1
        pd.DataFrame([dict(window=wn, arm=a, cook_sum=v[0], max_abs_resid=v[1], n_pairs=v[2])
                     for a, v in armsum.items()]).to_csv(f"{OUT}/six_arm_influence_{wn}.tsv", sep="\t", index=False)
    pd.DataFrame(pair_rows).to_csv(f"{OUT}/six_pair_influence.tsv", sep="\t", index=False)
    print("wrote leverage/resampling tables")


if __name__ == "__main__":
    main()
