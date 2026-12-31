#!/usr/bin/env python3
"""Lane B: derived summary tables.
  tables/exact_top_arm_pairs.tsv
  tables/accuracy_retention_tradeoff_real.tsv
  tables/key_stages.tsv
  tables/decomposition_of_drop.tsv
"""
import collections, csv, os, sys
import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from laneB_lib import GenomeData

OUTDIR = "/home/erikg/phrs/reconciliation/lanes/B/tables"
GENOMES = ("CHM13", "HG002")


def write(path, header, rows):
    with open(path, "w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        for r in rows:
            w.writerow([f"{x:.6g}" if isinstance(x, float) and np.isfinite(x) else ("nan" if isinstance(x, float) else x)
                        for x in r])


def main():
    # calibration curves read from tables
    cal_margin = collections.defaultdict(dict)
    for r in csv.DictReader(open(f"{OUTDIR}/margin_calibration_curve.tsv"), delimiter="\t"):
        if r["group"] == "with_other":
            cal_margin[r["genome"]][int(r["margin"])] = float(r["p_true"])
    cal_mapq = {}
    for r in csv.DictReader(open(f"{OUTDIR}/calibration_human_hic.tsv"), delimiter="\t"):
        if r["filter_type"] == "mapq_ge":
            cal_mapq[(r["genome"], int(r["threshold"]))] = float(r["accuracy"])

    top_rows = []
    trade_rows = []
    for G in GENOMES:
        d = GenomeData(G, 50000)
        for armset in (0, 3):
            A = d.arm_setup(armset)
            univ = d.m_in & A["karm"] & d.wfin
            idx = np.nonzero(univ)[0]
            cc = collections.Counter(); ww = collections.Counter()
            for k in idx:
                i, j = A["a1"][k], A["a2"][k]
                key = tuple(sorted((A["arms"][i], A["arms"][j])))
                cc[key] += 1
                ww[key] += A["val"][k]
            tot_val = float(A["val"][idx].sum())
            for pair, w in ww.most_common(30):
                i, j = A["ai"][pair[0]], A["ai"][pair[1]]
                sim = 1 - d.D[(pair[0], pair[1])]
                cls = A["cls_map"].get(frozenset((i, j)), -1)
                excl = int(pair[0] in d.EXM_g) + int(pair[1] in d.EXM_g)
                top_rows.append([G, 50000, armset, pair[0], pair[1], cc[pair], w, w / tot_val,
                                 sim, ["low", "third", "top"][cls] if cls >= 0 else "unclassed",
                                 excl])
        # accuracy-retention tradeoff on base clean-arm flank contacts
        A = d.arm_setup(3)
        base_mask = d.m_in & A["karm"] & d.wfin & d.RD & (d.m_ed <= 10) & ~d.m_ov & ~d.m_cp
        nbase = int((base_mask & A["karm"] & d.wfin).sum())
        # base row
        M = d.make_matrix(A, base_mask)
        rhob = d.rho_matrix(A, M)
        # calibrated accuracy for base: average exact-margin p over contacts with margin defined;
        # contacts without margin use missing-other p (reported separately)
        pmiss = 0.0
        for r in csv.DictReader(open(f"{OUTDIR}/margin_calibration_curve.tsv"), delimiter="\t"):
            if r["genome"] == G and r["group"] == "missing_other":
                pmiss = float(r["p_true"])
        pm = cal_margin[G]
        pp = []
        for k in np.nonzero(base_mask & A["karm"] & d.wfin)[0]:
            m = int(d.m_mg[k])
            pp.append(pm.get(m, pmiss) if m >= 0 else pmiss)
        trade_rows.append([G, 50000, 3, "base", "", nbase, 1.0, rhob,
                           float(np.mean(pp)) if pp else np.nan,
                           float(np.sum(pp)) if pp else np.nan, nbase])
        for mthr in range(0, 10):
            fm = base_mask & (d.m_mg >= mthr)
            n = int((fm & A["karm"] & d.wfin).sum())
            M = d.make_matrix(A, fm)
            rho = d.rho_matrix(A, M)
            pp = [pm.get(int(d.m_mg[k]), 1.0) for k in np.nonzero(fm & A["karm"] & d.wfin)[0]]
            trade_rows.append([G, 50000, 3, "margin_ge", mthr, n, n / nbase if nbase else np.nan,
                               rho, float(np.mean(pp)) if pp else np.nan,
                               float(np.sum(pp)) if pp else np.nan, nbase])
        for qthr in (0, 1, 2, 3, 5, 10, 20):
            fq = base_mask & (d.m_mq >= qthr)
            n = int((fq & A["karm"] & d.wfin).sum())
            M = d.make_matrix(A, fq)
            rho = d.rho_matrix(A, M)
            acc = cal_mapq.get((G, qthr), np.nan)
            trade_rows.append([G, 50000, 3, "mapq_ge", qthr, n, n / nbase if nbase else np.nan,
                               rho, acc, acc * n if np.isfinite(acc) else np.nan, nbase])
        print(f"# {G} done", flush=True)

    write(f"{OUTDIR}/exact_top_arm_pairs.tsv",
          ["genome", "res", "armset", "arm_a", "arm_b", "n_contacts", "total_val", "val_share",
           "sim", "sim_class", "n_excluded_arms"], top_rows)
    write(f"{OUTDIR}/accuracy_retention_tradeoff_real.tsv",
          ["genome", "res", "armset", "filter_type", "threshold", "n_retained", "retention_frac_base",
           "rho", "mean_calibrated_accuracy", "expected_true_contacts", "n_base"], trade_rows)

    # ---- key stages and decomposition from the tables already written ----
    act = {}
    for r in csv.DictReader(open(f"{OUTDIR}/actual_steps_summary.tsv"), delimiter="\t"):
        act[(r["genome"], int(r["armset"]), r["step"])] = r
    thin = {}
    for r in csv.DictReader(open(f"{OUTDIR}/thinning_vs_filter.tsv"), delimiter="\t"):
        thin[(r["genome"], int(r["armset"]), r["step"])] = r
    clean = {}
    for r in csv.DictReader(open(f"{OUTDIR}/clean_arm_exclusion.tsv"), delimiter="\t"):
        clean[(r["genome"], r["analysis"])] = r

    key_rows = []
    for G in GENOMES:
        # stage definitions: label, armset, actual step key, null source
        specs = [
            ("L0_pub_bins_all", 0, "pub_bins_all", None),
            ("L1_exact_all", 0, "ex_all", ("thin", 0, "pub_bins_to_exact")),
            ("L2_exact_clean", 3, "ex_all", ("clean", "clean_vs_random_arm_subsets")),
            ("L3_clean_edits10", 3, "ex_edits10", ("thin", 3, "ex_edits10")),
            ("L3_clean_nooverlap", 3, "ex_nooverlap", ("thin", 3, "ex_nooverlap")),
            ("L3_clean_margin0", 3, "ex_margin0", ("thin", 3, "ex_margin0")),
            ("L3_clean_margin3", 3, "ex_margin3", ("thin", 3, "ex_margin3")),
            ("L3_clean_margin9", 3, "ex_margin9", ("thin", 3, "ex_margin9")),
            ("L3_clean_mapq2", 3, "ex_mapq2", ("thin", 3, "ex_mapq2")),
            ("L3_clean_mapq2_margin3", 3, "ex_mapq2_margin3", ("thin", 3, "ex_mapq2_margin3")),
        ]
        for lab, armset, step, nullspec in specs:
            a = act[(G, armset, step)]
            if nullspec is None:
                null_name = ""
                nm = ns = q25 = q975 = pge = z = np.nan
            elif nullspec[0] == "thin":
                t = thin[(G, nullspec[1], nullspec[2])]
                null_name = f"uniform_thinning:{t['universe']}"
                nm = float(t["rho_null_mean"]); ns = float(t["rho_null_sd"])
                q25 = float(t["rho_null_q025"]); q975 = float(t["rho_null_q975"])
                pge = float(t["frac_null_ge_actual"]); z = float(t["z_actual_vs_null"])
            else:
                c = clean[(G, nullspec[1])]
                null_name = "random_arm_subsets_same_size"
                nm = float(c["null_mean"]); ns = float(c["null_sd"])
                q25 = float(c["null_q025"]); q975 = float(c["null_q975"])
                pge = float(c["frac_null_ge"]); z = float(c["z"])
            key_rows.append([G, 50000, lab, armset, step, int(a["n_retained"]), int(a["n_arm_pairs"]),
                             int(a["n_empty"]), float(a["coverage"]), float(a["rho"]),
                             float(a["boot_lo"]), float(a["boot_hi"]), float(a["boot_sd"]),
                             null_name, nm, ns, q25, q975, pge, z])
    write(f"{OUTDIR}/key_stages.tsv",
          ["genome", "res", "stage", "armset", "step", "n_retained", "n_arm_pairs", "n_empty",
           "coverage", "rho", "boot_lo", "boot_hi", "boot_sd", "null_name", "null_mean", "null_sd",
           "null_q025", "null_q975", "frac_null_ge_actual", "z_actual_vs_null"], key_rows)

    dec_rows = []
    for G in GENOMES:
        l0 = act[(G, 0, "pub_bins_all")]
        l1 = act[(G, 0, "ex_all")]
        l2 = act[(G, 3, "ex_all")]
        l3 = act[(G, 3, "ex_margin3")]
        t1 = thin[(G, 0, "pub_bins_to_exact")]
        c2 = clean[(G, "clean_vs_random_arm_subsets")]
        t3 = thin[(G, 3, "ex_margin3")]
        dec_rows.append([G, "L0_pub_bins_all_to_L1_exact_all", float(l0["rho"]), float(l1["rho"]),
                         float(l1["rho"]) - float(l0["rho"]), float(t1["rho_null_mean"]),
                         float(t1["rho_null_mean"]) - float(l0["rho"]),
                         float(l1["rho"]) - float(t1["rho_null_mean"]),
                         float(t1["frac_null_ge_actual"]), float(t1["z_actual_vs_null"])])
        dec_rows.append([G, "L1_exact_all_to_L2_exact_clean", float(l1["rho"]), float(l2["rho"]),
                         float(l2["rho"]) - float(l1["rho"]), float(c2["null_mean"]),
                         float(c2["null_mean"]) - float(l1["rho"]),
                         float(l2["rho"]) - float(c2["null_mean"]),
                         float(c2["frac_null_ge"]), float(c2["z"])])
        dec_rows.append([G, "L2_exact_clean_to_L3_clean_margin3", float(l2["rho"]), float(l3["rho"]),
                         float(l3["rho"]) - float(l2["rho"]), float(t3["rho_null_mean"]),
                         float(t3["rho_null_mean"]) - float(l2["rho"]),
                         float(l3["rho"]) - float(t3["rho_null_mean"]),
                         float(t3["frac_null_ge_actual"]), float(t3["z_actual_vs_null"])])
        dec_rows.append([G, "L0_to_L3_overall", float(l0["rho"]), float(l3["rho"]),
                         float(l3["rho"]) - float(l0["rho"]), np.nan, np.nan, np.nan, np.nan, np.nan])
    write(f"{OUTDIR}/decomposition_of_drop.tsv",
          ["genome", "transition", "rho_from", "rho_to", "delta_actual", "null_expected_rho_at_to",
           "delta_expected_from_information_loss", "excess_delta", "frac_null_ge_actual",
           "z_actual_vs_null"], dec_rows)
    print("wrote summary tables")


if __name__ == "__main__":
    main()
