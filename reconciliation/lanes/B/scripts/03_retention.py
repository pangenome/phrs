#!/usr/bin/env python3
"""Lane B: retention of contacts by similarity class, Jaccard, arm, mappability, edit/margin,
sequence class (PHR-side vs outside), and contact weight, for every flank-bridge filter step.

Outputs (tables/):
  retention_by_similarity.tsv     sim_class (fb_series low/third/top) and jaccard_quartile
  retention_continuous.tsv        Spearman of per-arm-pair retention fraction vs similarity
  retention_by_arm.tsv            per-arm retention (each contact attributed to both arms)
  retention_by_mappability.tsv    by allValidPairs MAPQ, places MAPQ, own edits, margin
  retention_by_sequence_class.tsv by PHR-side/far vs flank (published bins), distance from PHR edge,
                                  and PHR-flank arm flag (clean vs excluded)
  retention_by_weight.tsv         by decile of per-contact matrix contribution val
  side_class_stats.tsv            published-bin contact weights and Mantel rho within side classes
  sim_thresholds.tsv              class boundaries
"""
import csv, os, sys
import numpy as np
from scipy.stats import spearmanr, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from laneB_lib import GenomeData

OUTDIR = "/home/erikg/phrs/reconciliation/lanes/B/tables"
GENOMES = ("CHM13", "HG002")
ARMSETS = (0, 3)


def write_tsv(path, header, rows):
    with open(path, "w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        for r in rows:
            w.writerow([f"{x:.6g}" if isinstance(x, float) and np.isfinite(x) else ("nan" if isinstance(x, float) else x)
                        for x in r])


def label_mq(x):
    if x < 0: return "missing"
    if x == 0: return "0"
    if x == 1: return "1"
    if x == 2: return "2"
    if x <= 9: return "3-9"
    if x <= 19: return "10-19"
    return ">=20"


def label_edits(x):
    if x < 0: return "missing"
    if x == 0: return "0"
    if x == 1: return "1"
    if x == 2: return "2"
    if x <= 4: return "3-4"
    if x <= 10: return "5-10"
    return ">10"


def label_margin(x):
    if x < 0: return "missing"
    if x == 0: return "0"
    if x == 1: return "1"
    if x == 2: return "2"
    if x <= 8: return "3-8"
    return "9"


MQ_LABELS = ["0", "1", "2", "3-9", "10-19", ">=20", "missing"]
ED_LABELS = ["0", "1", "2", "3-4", "5-10", ">10", "missing"]
MG_LABELS = ["missing", "0", "1", "2", "3-8", "9"]
SIDE_GROUPS = ["both_flank", "any_phr_side", "far_overhang_only"]
SIDE_COMBOS = ["0-0", "0-1", "0-2", "1-1", "1-2", "2-2"]
DIST_BANDS = ["0-25kb", "25-50kb", "50-75kb", "75-100kb", "outside"]


def main():
    rows_sim = []
    rows_cont = []
    rows_arm = []
    rows_map = []
    rows_seq = []
    rows_wt = []
    rows_side = []
    rows_thr = []
    for G in GENOMES:
        d = GenomeData(G, 50000)
        n = d.nP
        # per-pair signed distance from PHR edge toward centromere (negative = PHR side, >100kb = far)
        edist = np.empty((n, 2), float)
        for k, p in enumerate(d.P):
            for j, (e, pos) in enumerate(((p[1], p[7]), (p[2], p[8]))):
                c, lo, hi, bs, edge, q = d.flank[e]
                edist[k, j] = (edge - pos) if q else (pos - edge)
        # side combo/group per pair (based on side1, side2: 0 flank, 1 PHR-side, 2 far)
        side_combo = np.array([f"{min(a, b)}-{max(a, b)}" for a, b in zip(d.side1, d.side2)])
        side_group = np.where((d.side1 == 0) & (d.side2 == 0), "both_flank",
                              np.where((d.side1 == 1) | (d.side2 == 1), "any_phr_side", "far_overhang_only"))
        # distance band for pairs (mean inward distance of the two mates)
        md = edist.mean(axis=1)
        dist_band = np.where(md < 25000, "0-25kb",
                             np.where(md < 50000, "25-50kb",
                                      np.where(md < 75000, "50-75kb",
                                               np.where(md <= 100000, "75-100kb", "outside"))))
        # mapq/edit/margin labels
        mq_lab = np.array([label_mq(int(x)) for x in d.m_mq])
        pmq_lab = np.array([label_mq(int(x)) for x in d.pl_mq])
        ed_lab = np.array([label_edits(int(x)) for x in d.m_ed])
        mg_lab = np.array([label_margin(int(x)) for x in d.m_mg])
        # PHR-flank arm flag (excluded_100pct arms of this genome)
        arm_phr = []
        for k in range(n):
            a_e1 = d.e1[k].replace("_MATERNAL", "").replace("_PATERNAL", "")
            a_e2 = d.e2[k].replace("_MATERNAL", "").replace("_PATERNAL", "")
            ne = int(a_e1 in d.EXM_g) + int(a_e2 in d.EXM_g)
            arm_phr.append(["both_clean", "one_excluded", "both_excluded"][ne])
        arm_phr = np.array(arm_phr)

        for armset in ARMSETS:
            A = d.arm_setup(armset)
            nA = A["nA"]
            # per-pair similarity class label and Jaccard quartile
            sim_lab = np.array(["unclassed"] * n, dtype=object)
            J_lab = np.array(["unclassed"] * n, dtype=object)
            qJ = np.quantile(A["J_pairs"], [.25, .5, .75])
            for k in range(n):
                i, j = A["a1"][k], A["a2"][k]
                if i >= 0 and j >= 0 and i != j:
                    c = A["cls_map"].get(frozenset((i, j)), None)
                    if c is not None:
                        sim_lab[k] = ["low", "third", "top"][c]
            pair_j = {}
            for t, (i, j) in enumerate(A["pairs"]):
                pair_j[frozenset((i, j))] = A["J_pairs"][t]
            for k in range(n):
                i, j = A["a1"][k], A["a2"][k]
                if i >= 0 and j >= 0 and i != j:
                    jv = pair_j.get(frozenset((i, j)), None)
                    if jv is not None:
                        if jv <= qJ[0]: J_lab[k] = "Q1_lowest"
                        elif jv <= qJ[1]: J_lab[k] = "Q2"
                        elif jv <= qJ[2]: J_lab[k] = "Q3"
                        else: J_lab[k] = "Q4_most_similar"
            # thresholds table
            rows_thr.append([G, 50000, armset, nA, len(A["pairs"]), f"{A['q2']:.6g}", f"{A['q3']:.6g}",
                             *[int((A["cls_pair"] == k).sum()) for k in range(3)],
                             f"{qJ[0]:.6g}", f"{qJ[1]:.6g}", f"{qJ[2]:.6g}"])

            univ_pub = A["karm"] & d.wfin
            univ_ex = d.m_in & A["karm"] & d.wfin
            # weight deciles within each universe (rank-based equal-count bins 1..10)
            def deciles(mask):
                dec = np.zeros(n, int)
                idx = np.nonzero(mask)[0]
                order = idx[np.argsort(A["val"][idx], kind="stable")]
                bins = np.minimum((np.arange(len(order)) * 10) // max(len(order), 1), 9) + 1
                dec[order] = bins
                return dec
            wdec_pub = deciles(univ_pub)
            wdec_ex = deciles(univ_ex)

            # list of (step, universe label, universe mask, filter mask) to tabulate
            step_dict = dict(d.steps_all)
            jobs = []
            jobs.append(("pub_bins_all", "pub_bins", univ_pub, np.ones(n, bool)))
            jobs.append(("pub_bins_to_exact", "pub_bins", univ_pub, step_dict["ex_all"]))
            for name, mask in d.steps_all:
                if name.startswith("ex_"):
                    jobs.append((name, "exact_window", univ_ex, mask))

            for step, univ_name, univ, fmask in jobs:
                ret = fmask & univ
                # --- similarity / jaccard strata ---
                for stype, labels, lab_order in (("sim_class", sim_lab, ["low", "third", "top"]),
                                                 ("jaccard_quartile", J_lab,
                                                  ["Q1_lowest", "Q2", "Q3", "Q4_most_similar"])):
                    for lab in lab_order:
                        s = univ & (labels == lab)
                        sr = s & fmask
                        rows_sim.append([G, 50000, armset, step, univ_name, stype, lab,
                                         int(s.sum()), int(sr.sum()),
                                         int(sr.sum()) / int(s.sum()) if s.sum() else np.nan,
                                         float(A["val"][np.nonzero(s)[0]].sum()),
                                         float(A["val"][np.nonzero(sr)[0]].sum()),
                                         float(A["val"][np.nonzero(sr)[0]].sum()) /
                                         float(A["val"][np.nonzero(s)[0]].sum())
                                         if float(A["val"][np.nonzero(s)[0]].sum()) > 0 else np.nan])
                # --- continuous retention vs similarity per arm pair ---
                for metric, vals in (("sim_1_minus_distance", A["sim_pairs"]),
                                     ("jaccard", A["J_pairs"])):
                    # arm-pair counts in universe and retained
                    nu = np.zeros(len(A["pairs"]), int)
                    nr = np.zeros(len(A["pairs"]), int)
                    # map pair indices via a1,a2
                    pair_idx = {}
                    for t, (i, j) in enumerate(A["pairs"]):
                        pair_idx[frozenset((i, j))] = t
                    idxu = np.nonzero(univ)[0]
                    for k in idxu:
                        t = pair_idx.get(frozenset((A["a1"][k], A["a2"][k])))
                        if t is not None:
                            nu[t] += 1
                            if fmask[k]:
                                nr[t] += 1
                    m = nu > 0
                    if m.sum() >= 3:
                        rho_c = spearmanr(vals[m], nr[m] / nu[m])[0]
                        wu = np.zeros(len(A["pairs"])); wr = np.zeros(len(A["pairs"]))
                        for k in idxu:
                            t = pair_idx.get(frozenset((A["a1"][k], A["a2"][k])))
                            if t is not None:
                                wu[t] += A["val"][k]
                                if fmask[k]:
                                    wr[t] += A["val"][k]
                        mm = wu > 0
                        rho_w = spearmanr(vals[mm], wr[mm] / wu[mm])[0] if mm.sum() >= 3 else np.nan
                    else:
                        rho_c = rho_w = np.nan
                    rows_cont.append([G, 50000, armset, step, univ_name, metric, rho_c, rho_w,
                                      int(m.sum())])
                # --- per-arm retention ---
                uidx = np.nonzero(univ)[0]
                ridx = np.nonzero(ret)[0]
                for ai_ in range(nA):
                    cu = int(((A["a1"][uidx] == ai_) | (A["a2"][uidx] == ai_)).sum())
                    cr = int(((A["a1"][ridx] == ai_) | (A["a2"][ridx] == ai_)).sum())
                    wu = float(A["val"][uidx][(A["a1"][uidx] == ai_) | (A["a2"][uidx] == ai_)].sum() / 2)
                    wr = float(A["val"][ridx][(A["a1"][ridx] == ai_) | (A["a2"][ridx] == ai_)].sum() / 2)
                    arm = A["arms"][ai_]
                    rows_arm.append([G, 50000, armset, step, arm, int(arm in d.EXM_g),
                                     cu, cr, cr / cu if cu else np.nan, wu, wr,
                                     wr / wu if wu > 0 else np.nan])
                # --- mappability strata ---
                for stype, labels, lab_order in (("mapq_allvalidpairs", mq_lab, MQ_LABELS),
                                                 ("mapq_places", pmq_lab, MQ_LABELS),
                                                 ("own_edits", ed_lab, ED_LABELS),
                                                 ("margin", mg_lab, MG_LABELS)):
                    for lab in lab_order:
                        s = univ & (labels == lab)
                        sr = s & fmask
                        if s.sum() == 0: continue
                        wu = float(A["val"][np.nonzero(s)[0]].sum())
                        wr = float(A["val"][np.nonzero(sr)[0]].sum())
                        rows_map.append([G, 50000, armset, step, univ_name, stype, lab,
                                         int(s.sum()), int(sr.sum()),
                                         int(sr.sum()) / int(s.sum()),
                                         wu, wr, wr / wu if wu > 0 else np.nan])
                # --- sequence class: side groups (pub bins) and distance bands + arm flag ---
                if univ_name == "pub_bins":
                    for lab in SIDE_GROUPS + SIDE_COMBOS:
                        labels_arr = side_group if lab in SIDE_GROUPS else side_combo
                        s = univ & (labels_arr == lab)
                        if s.sum() == 0: continue
                        sr = s & fmask
                        wu = float(A["val"][np.nonzero(s)[0]].sum())
                        wr = float(A["val"][np.nonzero(sr)[0]].sum())
                        rows_seq.append([G, 50000, armset, step, univ_name, "side_class", lab,
                                         int(s.sum()), int(sr.sum()),
                                         int(sr.sum()) / int(s.sum()), wu, wr,
                                         wr / wu if wu > 0 else np.nan])
                else:
                    for stype, labels, lab_order in (("dist_to_phr_edge", dist_band, DIST_BANDS),
                                                     ("phr_flank_arm", arm_phr,
                                                      ["both_clean", "one_excluded", "both_excluded"])):
                        for lab in lab_order:
                            s = univ & (labels == lab)
                            if s.sum() == 0: continue
                            sr = s & fmask
                            wu = float(A["val"][np.nonzero(s)[0]].sum())
                            wr = float(A["val"][np.nonzero(sr)[0]].sum())
                            rows_seq.append([G, 50000, armset, step, univ_name, stype, lab,
                                             int(s.sum()), int(sr.sum()),
                                             int(sr.sum()) / int(s.sum()), wu, wr,
                                             wr / wu if wu > 0 else np.nan])
                # --- contact weight deciles ---
                wdec = wdec_pub if univ_name == "pub_bins" else wdec_ex
                for dec in range(1, 11):
                    s = univ & (wdec == dec)
                    if s.sum() == 0: continue
                    sr = s & fmask
                    wu = float(A["val"][np.nonzero(s)[0]].sum())
                    wr = float(A["val"][np.nonzero(sr)[0]].sum())
                    rows_wt.append([G, 50000, armset, step, univ_name, dec,
                                    int(s.sum()), int(sr.sum()), int(sr.sum()) / int(s.sum()),
                                    wu, wr, wr / wu if wu > 0 else np.nan])

            # --- side-class matrix stats for pub universe ---
            for lab in SIDE_GROUPS + SIDE_COMBOS:
                labels_arr = side_group if lab in SIDE_GROUPS else side_combo
                smask = univ_pub & (labels_arr == lab)
                # rho of the published-bin matrix restricted to this class, on the armset
                M = d.make_matrix(A, smask)
                c = M[A["II"], A["JJ"]]
                nz = c > 0
                rho = d.rho_matrix(A, M)
                rho_nz = float(spearmanr(A["sim_pairs"][nz], c[nz])[0]) if nz.sum() >= 3 else np.nan
                rows_side.append([G, 50000, armset, lab, int(smask.sum()),
                                  float(A["val"][np.nonzero(smask)[0]].sum()),
                                  int((c > 0).sum()), rho, rho_nz,
                                  *[int((smask & (sim_lab == l)).sum()) for l in ("low", "third", "top")],
                                  *[float(A["val"][np.nonzero(smask & (sim_lab == l))[0]].sum())
                                    for l in ("low", "third", "top")]])
        print(f"# {G} done", flush=True)

    write_tsv(f"{OUTDIR}/retention_by_similarity.tsv",
              ["genome", "res", "armset", "step", "universe", "stratum_type", "stratum",
               "n_universe", "n_retained", "retention_count", "weight_universe", "weight_retained",
               "retention_weight"], rows_sim)
    write_tsv(f"{OUTDIR}/retention_continuous.tsv",
              ["genome", "res", "armset", "step", "universe", "metric", "spearman_retention_count_vs_sim",
               "spearman_retention_weight_vs_sim", "n_arm_pairs_observed"], rows_cont)
    write_tsv(f"{OUTDIR}/retention_by_arm.tsv",
              ["genome", "res", "armset", "step", "arm", "excluded_100pct", "n_universe_contacts",
               "n_retained_contacts", "retention_count", "weight_universe", "weight_retained",
               "retention_weight"], rows_arm)
    write_tsv(f"{OUTDIR}/retention_by_mappability.tsv",
              ["genome", "res", "armset", "step", "universe", "stratum_type", "stratum",
               "n_universe", "n_retained", "retention_count", "weight_universe", "weight_retained",
               "retention_weight"], rows_map)
    write_tsv(f"{OUTDIR}/retention_by_sequence_class.tsv",
              ["genome", "res", "armset", "step", "universe", "stratum_type", "stratum",
               "n_universe", "n_retained", "retention_count", "weight_universe", "weight_retained",
               "retention_weight"], rows_seq)
    write_tsv(f"{OUTDIR}/retention_by_weight.tsv",
              ["genome", "res", "armset", "step", "universe", "weight_decile",
               "n_universe", "n_retained", "retention_count", "weight_universe", "weight_retained",
               "retention_weight"], rows_wt)
    write_tsv(f"{OUTDIR}/side_class_stats.tsv",
              ["genome", "res", "armset", "side_class", "n_contacts", "total_val", "n_nonzero_arm_pairs",
               "rho", "rho_nonzero", "n_low", "n_third", "n_top", "val_low", "val_third", "val_top"],
              rows_side)
    write_tsv(f"{OUTDIR}/sim_thresholds.tsv",
              ["genome", "res", "armset", "n_arms", "n_arm_pairs", "sim_q2", "sim_q3",
               "n_pairs_low", "n_pairs_third", "n_pairs_top", "jaccard_q25", "jaccard_q50", "jaccard_q75"],
              rows_thr)
    print("wrote retention tables")


if __name__ == "__main__":
    main()
