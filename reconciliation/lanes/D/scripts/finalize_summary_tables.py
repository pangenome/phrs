#!/usr/bin/env python3
"""Assemble compact summary tables for the Lane D report.

Outputs:
  tables/resampling_summary.tsv
  tables/phr_vs_flank_statistics.tsv
  tables/analysis_manifest.tsv
"""
import os, sys
import numpy as np
import pandas as pd

ROOT = "/home/erikg/phrs"
OUT = f"{ROOT}/reconciliation/lanes/D/tables"


def q(x, p):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.percentile(x, p)) if len(x) else np.nan


def main():
    sm = pd.read_csv(f"{OUT}/statistics_matrix.tsv", sep="\t")
    pb = pd.read_csv(f"{OUT}/poisson_bootstrap.tsv", sep="\t")
    loo = pd.read_csv(f"{OUT}/leave_one_out.tsv", sep="\t")
    rows = []
    for g, cfg in (("CHM13", "pub50_all"), ("CHM13", "exclean_all"), ("CHM13", "exclean_m3"),
                   ("HG002", "pub50_all"), ("HG002", "exclean_all"), ("HG002", "exclean_m3"),
                   ("CHM13", "cnt_0-100kb_main_m3"), ("HG002", "cnt_0-100kb_main_m3")):
        r = sm[(sm.genome == g) & (sm.config == cfg)].iloc[0]
        b = pb[(pb.genome == g) & (pb.config == cfg)]
        l = loo[(loo.genome == g) & (loo.config == cfg)]
        def rng(kind, col):
            x = l[l.kind == kind][col].dropna()
            return (float(x.min()), float(x.max())) if len(x) else (np.nan, np.nan)
        ma_arm = rng("arm", "mantel_left"); ma_chr = rng("chromosome", "mantel_left")
        ma_com = rng("community", "mantel_left"); po_arm = rng("arm", "pois_full_left")
        po_com = rng("community", "pois_full_left")
        rows.append(dict(
            dataset=f"{g}:{cfg}", genome=g, config=cfg, n_arms=int(r.n_arms), n_pairs=int(r.n_pairs),
            mantel_rho=float(r.mantel_rho), mantel_p_perm=float(r.mantel_p_perm),
            mantel_boot_lo=float(r.mantel_boot_lo), mantel_boot_hi=float(r.mantel_boot_hi),
            mantel_chromboot_lo=float(r.mantel_chromboot_lo), mantel_chromboot_hi=float(r.mantel_chromboot_hi),
            mantel_kindperm_p=float(r.mantel_kindperm_p),
            pois_kindperm_p=np.nan,
            mantel_kindperm_null_median=float(r.mantel_kindperm_null_median),
            BW=float(r.BW), BW_perm_p=float(r.BW_perm_p),
            pois_full_top=float(r.pois_full_top_coef), pois_noarm_top=float(r.pois_noarm_top_coef),
            pois_full_boot_med=q(b.top_coef_full, 50), pois_full_boot_lo=q(b.top_coef_full, 2.5),
            pois_full_boot_hi=q(b.top_coef_full, 97.5),
            pois_noarm_boot_med=q(b.top_coef_noarm, 50), pois_noarm_boot_lo=q(b.top_coef_noarm, 2.5),
            pois_noarm_boot_hi=q(b.top_coef_noarm, 97.5),
            loo_arm_mantel_lo=ma_arm[0], loo_arm_mantel_hi=ma_arm[1],
            loo_chrom_mantel_lo=ma_chr[0], loo_chrom_mantel_hi=ma_chr[1],
            loo_community_mantel_lo=ma_com[0], loo_community_mantel_hi=ma_com[1],
            loo_arm_pois_full_lo=po_arm[0], loo_arm_pois_full_hi=po_arm[1],
            loo_community_pois_full_lo=po_com[0], loo_community_pois_full_hi=po_com[1],
        ))
    # six-genome summaries
    sv = pd.read_csv(f"{OUT}/six_poisson_variants.tsv", sep="\t")
    sb = pd.read_csv(f"{OUT}/six_poisson_bootstrap.tsv", sep="\t")
    sk = pd.read_csv(f"{OUT}/six_perm_kind.tsv", sep="\t")
    sc = pd.read_csv(f"{OUT}/six_leave_chrom.tsv", sep="\t")
    sl = pd.read_csv(f"{OUT}/six_poisson_loo.tsv", sep="\t")
    smx = pd.read_csv(f"{OUT}/six_matrix_stats.tsv", sep="\t")
    for wn in ("0-100kb", "100-600kb"):
        r = sv[(sv.window == wn) & (sv.armset == "main") & (sv.margin == 3)].iloc[0]
        b = sb[sb.window == wn]
        k = sk[sk.window == wn]
        obs = float(r.full_joint_top_coef)
        kp = float((1 + (k.top_coef_full.values >= obs).sum()) / (1 + len(k)))
        c = sc[sc.window == wn]
        la = sl[(sl.window == wn) & (sl.kind == "leave_one_arm")]
        lcom = sl[(sl.window == wn) & (sl.kind == "leave_one_community")]
        mx = smx[smx.window == wn].iloc[0]
        rows.append(dict(
            dataset=f"six_genome:{wn}:main_m3", genome="six_genome", config=f"{wn}_main_m3",
            n_arms=int(r.n_arms), n_pairs=int(r.n_rows),
            mantel_rho=float(mx.mantel_rho_pooled), mantel_p_perm=np.nan,
            mantel_boot_lo=np.nan, mantel_boot_hi=np.nan, mantel_chromboot_lo=np.nan, mantel_chromboot_hi=np.nan,
            mantel_kindperm_p=np.nan, pois_kindperm_p=kp, mantel_kindperm_null_median=q(k.top_coef_full, 50),
            BW=float(mx.BW_pooled), BW_perm_p=np.nan,
            pois_full_top=obs, pois_noarm_top=float(r.full_noarm_top_coef),
            pois_full_boot_med=q(b.full_joint, 50), pois_full_boot_lo=q(b.full_joint, 2.5),
            pois_full_boot_hi=q(b.full_joint, 97.5),
            pois_noarm_boot_med=q(b.full_noarm, 50), pois_noarm_boot_lo=q(b.full_noarm, 2.5),
            pois_noarm_boot_hi=q(b.full_noarm, 97.5),
            loo_arm_mantel_lo=np.nan, loo_arm_mantel_hi=np.nan,
            loo_chrom_mantel_lo=np.nan, loo_chrom_mantel_hi=np.nan,
            loo_community_mantel_lo=np.nan, loo_community_mantel_hi=np.nan,
            loo_arm_pois_full_lo=float(la.ratio_full.min()), loo_arm_pois_full_hi=float(la.ratio_full.max()),
            loo_community_pois_full_lo=float(lcom.ratio_full.min()), loo_community_pois_full_hi=float(lcom.ratio_full.max()),
        ))
    # add six-genome chromosome LOO and bootstrap CIs to a second small table? merge into summary note columns
    pd.DataFrame(rows).to_csv(f"{OUT}/resampling_summary.tsv", sep="\t", index=False)

    defs = [
        dict(statistic="Mantel/Spearman (arm pairs)",
             target_and_matrix="arm-pair similarity (1-D_final33) vs contact density/count; same inter-chromosomal arm-pair universe",
             example="flank pub50 all arms CHM13 0.533 / HG002 0.524; exact clean m3 0.110 / 0.143; six-genome mean 0.176",
             estimates="monotone association across all arm pairs; sensitive to pair universe and high-leverage pairs; permutation null keeps shared-arm dependence but not arm propensity",
             conditions_on="nothing; raw pair-level association"),
        dict(statistic="partial Mantel / degree-corrected oe",
             target_and_matrix="same arm-pair matrix; ranks residualised on arm type, size, PHR length, contact propensity (and compartment/Alu/L1)",
             example="exclean_m3 CHM13 partial 0.041, oe 0.089; HG002 partial 0.086, oe 0.073; pub50_all partial ~0.40",
             estimates="rank association after linear adjustment for arm-level covariates/contact propensity",
             conditions_on="arm type, size/length and node contact propensity; propensity is derived from the same contact matrix"),
        dict(statistic="B/W (between/within community mean)",
             target_and_matrix="mean contact between communities / mean contact within communities (754-seed partition)",
             example="pub50_all arm-level CHM13 0.054 / HG002 0.008; exact clean m3 0.645 / 0.863; six-genome pooled count 0.740/0.820",
             estimates="ratio of mean contact in different- vs same-community arm pairs; depends on community sizes, aggregation level (arm vs haplotype label) and arm propensities",
             conditions_on="community partition; no covariates or arm effects in raw B/W"),
        dict(statistic="Poisson full joint (arm effects + covariates + classes)",
             target_and_matrix="contact count/density per arm pair; per-genome intercepts, exposure log(NH_i NH_j) for counts, per-arm effects, full covariates (same type, size ratio, acro/XY, |log PHR length diff|, |diff compartment/Alu/L1|), top/third classes",
             example="six-genome 0-100 kb 1.120 fb-cov / 1.110 full-cov; 100-600 kb 1.146 / 1.138; CHM13 exclean_m3 0.845, HG002 1.188 (wide CIs)",
             estimates="multiplicative contact ratio of top vs lower similarity quarter conditional on arm propensities and covariates; arm effects absorb between-arm contact propensity",
             conditions_on="per-arm contact propensity, arm covariates, exposure"),
        dict(statistic="Poisson no-arm / covariates only",
             target_and_matrix="same rows; no per-arm effects",
             example="six-genome 0-100 kb 1.551 full-cov, 1.579 fb-cov; 100-600 kb 1.740/1.737",
             estimates="similarity-class ratio when no arm-level propensity is conditioned on; includes between-arm propensity differences",
             conditions_on="covariates only"),
        dict(statistic="Poisson dissimilar baseline",
             target_and_matrix="arm effects + covariates fitted only on lower-half pairs; top ratio = observed/predicted top contacts",
             example="six-genome 0-100 kb 1.726 full-cov / 1.846 fb-cov; 100-600 kb 1.885/1.972",
             estimates="excess top-class contacts relative to a baseline extrapolated from lower-class contacts only; sensitive to arm propensity estimates from the lowest-similarity pairs",
             conditions_on="arm effects from lower half only"),
        dict(statistic="Continuous similarity in Poisson model",
             target_and_matrix="linear similarity term in same full Poisson model",
             example="six-genome 0-100 kb 1.034 per 0.1 similarity (top-vs-low at mean 1.080); 100-600 kb 1.013 (1.031)",
             estimates="average log-linear slope per unit similarity; averages weak low-similarity trend and top tail",
             conditions_on="arm effects + covariates"),
        dict(statistic="PHR contact_certain_ratio (reference; different matrix)",
             target_and_matrix="certain PHR contacts (extra edits >=3) across four assays; expected from contact-free simulations; per-map arm effects, covariates, 21 distance classes, top/third similarity classes",
             example="combined sim_ratio 2.96 [1.65,5.31], third 1.51, community 1.84; per-map 2.01-5.45 (data/audit_sources/contact3d/ratio/main.tsv)",
             estimates="density ratio of most-similar vs lower-class certain PHR contacts on a different (PHR) matrix, calibrated by simulated true contacts",
             conditions_on="simulated expected density + arm effects + covariates + distance classes"),
    ]
    pd.DataFrame(defs).to_csv(f"{OUT}/phr_vs_flank_statistics.tsv", sep="\t", index=False)

    manifest = [
        ("scripts/build_flank_matrices.py", "builds all arm-level matrices (published 50 kb, exact window ladder, places counts) from moosefs inputs"),
        ("scripts/stats_lib.py", "shared Mantel/partial Mantel/B-W/Poisson GLM and pair-frame utilities"),
        ("scripts/analyze_flanks.py", "same-matrix statistics across 44 matrix configs (statistics_matrix.tsv, poisson_bootstrap.tsv, bw_haplotype_published.tsv)"),
        ("scripts/six_genome_poisson.py", "six-genome Poisson model: exact fb_pois reproduction + variants/LOO/diagnostics"),
        ("scripts/arm_effects_and_covariates.py", "arm-effect diagnostics, covariate sequences, community models"),
        ("scripts/leverage_and_resampling.py", "leave-one-out, pair/arm influence, six-genome bootstrap and arm-kind permutation"),
        ("scripts/continuous_vs_categorical.py", "continuous vs categorical similarity, similarity bins, six-genome pooled Mantel/BW"),
        ("scripts/distance_class_check.py", "distance-class fixed-effect check on contact-level rows"),
        ("scripts/matched_sd_laneD.py", "matched non-subtelomeric SD overlap and statistics"),
        ("scripts/finalize_summary_tables.py", "assembles resampling_summary.tsv and phr_vs_flank_statistics.tsv"),
        ("tables/statistics_matrix.tsv", "main same-matrix statistics table (44 genome/config rows)"),
        ("tables/six_poisson_variants.tsv", "six-genome Poisson variants over window/armset/margin"),
        ("tables/six_poisson_diagnostics.tsv", "six-genome arm-effect/corridor diagnostics"),
        ("tables/six_poisson_arm_effects.tsv", "six-genome per-arm joint/dissimilar/no-class effects"),
        ("tables/six_poisson_loo.tsv", "six-genome leave-one-arm/community-out"),
        ("tables/six_poisson_bootstrap.tsv", "six-genome arm-resampling bootstrap"),
        ("tables/six_perm_kind.tsv", "six-genome similarity-within-arm-kind permutation"),
        ("tables/six_leave_chrom.tsv", "six-genome leave-one-chromosome-out"),
        ("tables/six_pair_influence.tsv", "six-genome top residual/Cook's D pairs"),
        ("tables/six_matrix_stats.tsv", "six-genome pooled Mantel and B/W on count matrices"),
        ("tables/continuous_vs_categorical.tsv", "continuous vs categorical similarity summary"),
        ("tables/similarity_bins.tsv", "similarity-bin shape, crude and model-adjusted"),
        ("tables/distance_class_check.tsv", "with/without distance-class fixed effects"),
        ("tables/arm_effect_diagnostics.tsv", "single-genome arm effect vs propensity/similarity/covariate correlations"),
        ("tables/covariate_sequence.tsv", "sequential covariate adjustment of Mantel/Poisson similarity effect"),
        ("tables/community_model.tsv", "arm vs community fixed effects and combined model"),
        ("tables/six_arm_effect_diagnostics.tsv", "six-genome arm-effect correlations (unique partner definition)"),
        ("tables/six_community_model.tsv", "six-genome community fixed-effects models"),
        ("tables/leave_one_out.tsv", "leave-one-arm/chromosome/community out summaries"),
        ("tables/arm_leverage.tsv", "per-arm rank contribution and Poisson Cook's D"),
        ("tables/pair_influence.tsv", "top pair-level leverage/Pearson residuals"),
        ("tables/resampling_summary.tsv", "compact resampling/LOO summary for key configs"),
        ("tables/matched_sd_overlap.tsv", "matched-SD selection and contact-table overlap"),
        ("tables/matched_sd_balance.tsv", "matched PHR vs control covariate balance"),
        ("tables/matched_sd_stats.tsv", "matched-SD Spearman and categorical contrasts"),
        ("tables/bw_haplotype_published.tsv", "haplotype-label B/W on published flank matrices"),
        ("tables/crossfit_propensity.tsv", "cross-fitted arm-propensity held-out splits"),
        ("tables/crossfit_summary.tsv", "cross-fitted held-out similarity-class ratio summary"),
        ("tables/pair_exclusion_check.tsv", "effect of excluding chr12_q-chr4_p / chr13_q-chr1_q"),
        ("tables/phr_vs_flank_statistics.tsv", "what each statistic estimates + reference values"),
    ]
    pd.DataFrame(manifest, columns=["file", "description"]).to_csv(f"{OUT}/analysis_manifest.tsv", sep="\t", index=False)
    print("wrote summary tables")


if __name__ == "__main__":
    main()
