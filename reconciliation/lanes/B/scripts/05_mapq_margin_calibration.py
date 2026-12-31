#!/usr/bin/env python3
"""Lane B: do MAPQ and edit margin capture different information; conditional retention;
calibrated placement probabilities and weighted-contact accuracy/retention tradeoffs.

Outputs:
  tables/mapq_margin_overlap.tsv
  tables/conditional_retention_mapq_margin.tsv
  tables/mapq_margin_correlations.tsv
  tables/margin_calibration_curve.tsv            (Hi-C planted-contact truth from genome_split wgh)
  tables/calibration_human_hic.tsv               (MAPQ / margin accuracy and true-retention)
  tables/accuracy_retention_margin_tech.tsv      (Hi-C + Pore-C + CiFi margin accuracy/retention)
  tables/weighted_contacts_flank.tsv             (real clean-arm flank Mantel with calibrated weights)
"""
import collections, csv, os, sys
import numpy as np
from scipy.stats import spearmanr, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from laneB_lib import GenomeData, JACCARD_TSV

OUTDIR = "/home/erikg/phrs/reconciliation/lanes/B/tables"
REPO_FB = "/home/erikg/phrs/data/audit_sources/flank_bridge"
MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
GENOMES = ("CHM13", "HG002")
ARMSETS = (0, 3)


def write_tsv(path, header, rows):
    with open(path, "w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        for r in rows:
            w.writerow([f"{x:.6g}" if isinstance(x, float) and np.isfinite(x) else ("nan" if isinstance(x, float) else x)
                        for x in r])


def fast_rho_mask(d, A, mask, weights=None):
    """Spearman rho on the arm matrix built from mask; optional per-contact multiplicative weights."""
    v = A["val"].copy()
    if weights is not None:
        v = v * weights
    idx = np.nonzero(mask & A["karm"] & d.wfin)[0]
    M = np.zeros((A["nA"], A["nA"]), float)
    if len(idx):
        np.add.at(M, (A["a1"][idx], A["a2"][idx]), v[idx])
        np.add.at(M, (A["a2"][idx], A["a1"][idx]), v[idx])
    return d.rho_matrix(A, M), M


# ---------------- Hi-C planted-contact truth calibration ----------------
def load_domains(G):
    d = collections.defaultdict(list)
    g = G.lower()
    for x in csv.DictReader(open(f"{MOOSE}/{g}_null.domains.tsv"), delimiter="\t"):
        for k in ("phr", "flank"):
            d[x["chrom"]].append((int(x[k + "_start"]), int(x[k + "_end"]), x["end"]))
    return d


def end_of(dom, c, p):
    for s, e, nm in dom.get(c, []):
        if s <= p < e:
            return nm
    return None


def truth_wgh(G):
    """Return list of dicts for hg002hictrue36 / chm13true36 with truth label."""
    dom = load_domains(G)
    fn = f"{MOOSE}/realdist/genome_split/{'hg002hictrue36' if G == 'HG002' else 'chm13true36'}.wgh.tsv"
    arm = lambda e: e.replace("_MATERNAL", "").replace("_PATERNAL", "")
    out = []
    for r in csv.DictReader(open(fn), delimiter="\t"):
        t = r["read"].split(":")
        if len(t) == 7 and t[1] != t[4]:
            e1 = end_of(dom, t[1], int(t[2])); e2 = end_of(dom, t[4], int(t[5]))
            tp = tuple(sorted(arm(e) for e in (e1, e2))) if (e1 and e2) else None
        else:
            tp = None
        a, b = arm(r["end_a"]), arm(r["end_b"])
        true = tp is not None and tuple(sorted((a, b))) == tp
        has_other = r["other_a"] not in ("NA", "") and r["other_b"] not in ("NA", "")
        m = min(int(r["other_a"]), int(r["other_b"])) if has_other else -1
        mq = min(int(r["mapq_a"]), int(r["mapq_b"]))
        out.append(dict(true=true, has_other=has_other, margin=m, mapq=mq,
                        edits=max(int(r["edits_a"]), int(r["edits_b"])),
                        extra=int(r["extra_edits"])))
    return out


def mapq_bin(x):
    if x < 0: return "missing"
    if x == 0: return "0"
    if x == 1: return "1"
    if x == 2: return "2"
    if x <= 9: return "3-9"
    if x <= 19: return "10-19"
    return ">=20"


def main():
    # ------------------------------------------------ flank overlap / conditional retention
    ov_rows = []
    cond_rows = []
    corr_rows = []
    thr_pairs = [(mq, mg) for mq in (1, 2, 3, 5, 10, 20) for mg in (1, 2, 3, 9)]
    for G in GENOMES:
        d = GenomeData(G, 50000)
        for armset in ARMSETS:
            A = d.arm_setup(armset)
            univ = A["karm"] & d.wfin
            exact = d.m_in & univ
            base = exact & d.RD & (d.m_ed <= 10) & ~d.m_ov & ~d.m_cp
            for subset_name, mask0 in (("exact_window", exact),
                                       ("clean_readable_ed10_noov_nocopy", base if armset == 3 else base),
                                       ("all_exact", exact)):
                # only report exact_window and base to keep table compact; skip duplicate
                pass
            subsets = [("exact_window", exact),
                       ("readable_ed10_noov_nocopy", base)]
            for subset_name, mask0 in subsets:
                n0 = int(mask0.sum())
                for mq_thr, mg_thr in thr_pairs:
                    mq_mask = mask0 & (d.m_mq >= mq_thr)
                    mg_mask = mask0 & (d.m_mg >= mg_thr)
                    both = mask0 & (d.m_mq >= mq_thr) & (d.m_mg >= mg_thr)
                    nmq, nmg, nb = int(mq_mask.sum()), int(mg_mask.sum()), int(both.sum())
                    union = nmq + nmg - nb
                    jac = nb / union if union > 0 else np.nan
                    p_mg_given_mq = nb / nmq if nmq > 0 else np.nan
                    p_mq_given_mg = nb / nmg if nmg > 0 else np.nan
                    ov_rows.append([G, 50000, armset, subset_name, mq_thr, mg_thr, n0,
                                    nmq, nmg, nb, nmq / n0, nmg / n0, jac,
                                    p_mg_given_mq, p_mq_given_mg])
                # conditional retention by mq and margin bins within subset
                if subset_name == "readable_ed10_noov_nocopy":
                    for lab in ["0", "1", "2", ">=3"]:
                        if lab == ">=3":
                            mm = mask0 & (d.m_mq >= 3)
                        else:
                            mm = mask0 & (d.m_mq == int(lab))
                        if mm.sum() == 0: continue
                        cond_rows.append([G, 50000, armset, "mapq_bin", lab, int(mm.sum()),
                                          float(np.mean(d.m_mg[mm] >= 1)) if mm.sum() else np.nan,
                                          float(np.mean(d.m_mg[mm] >= 3)) if mm.sum() else np.nan,
                                          float(np.mean(d.m_mg[mm] >= 9)) if mm.sum() else np.nan,
                                          float(np.mean(d.m_mg[mm] < 0)) if mm.sum() else np.nan,
                                          np.nan, np.nan])
                    for lab in ["missing", "0", "1", "2", "3-8", "9"]:
                        if lab == "missing": mm = mask0 & (d.m_mg < 0)
                        elif lab == "9": mm = mask0 & (d.m_mg == 9)
                        elif lab == "3-8": mm = mask0 & (d.m_mg >= 3) & (d.m_mg <= 8)
                        else: mm = mask0 & (d.m_mg == int(lab))
                        if mm.sum() == 0: continue
                        cond_rows.append([G, 50000, armset, "margin_bin", lab, int(mm.sum()),
                                          np.nan, np.nan, np.nan, np.nan,
                                          float(np.mean(d.m_mq[mm] >= 2)) if mm.sum() else np.nan,
                                          float(np.mean(d.m_mq[mm] >= 10)) if mm.sum() else np.nan])
            # correlations among features on exact universe and base
            for subset_name, mask0 in subsets:
                mm = mask0 & d.RD
                if mm.sum() < 3: continue
                corr_rows.append([G, 50000, armset, subset_name, int(mm.sum()),
                                  float(spearmanr(d.m_mq[mm], d.m_mg[mm])[0]),
                                  float(spearmanr(d.pl_mq[mm], d.m_mg[mm])[0]),
                                  float(spearmanr(d.m_mq[mm], d.m_ed[mm])[0]),
                                  float(spearmanr(d.m_mg[mm], d.m_ed[mm])[0]),
                                  float(spearmanr(d.pl_mq[mm], d.m_ed[mm])[0]),
                                  float(spearmanr(d.m_mq[mm], d.pl_mq[mm])[0])])
        print(f"# overlap {G} done", flush=True)

    # ------------------------------------------------ calibration from planted Hi-C sims
    cal_rows = []
    cal_curve = []
    phat_margin = {}
    phat_mapq = {}
    acc_rows = []
    for G in GENOMES:
        tr = truth_wgh(G)
        ed10 = [x for x in tr if x["edits"] <= 10]
        n_tot = len(ed10); n_true_tot = sum(x["true"] for x in ed10)
        # margin curve among contacts with other columns
        other = [x for x in ed10 if x["has_other"]]
        n_other = len(other); n_true_other = sum(x["true"] for x in other)
        # exact margin bins -> p_true
        curve = {}
        for m in sorted({x["margin"] for x in other}):
            sub = [x for x in other if x["margin"] == m]
            nt = sum(x["true"] for x in sub); nf = len(sub) - nt
            p = nt / len(sub)
            curve[m] = p
            cal_curve.append([G, "with_other", m, len(sub), nt, nf, p])
        # missing-other group
        miss = [x for x in ed10 if not x["has_other"]]
        nt_m = sum(x["true"] for x in miss)
        cal_curve.append([G, "missing_other", -1, len(miss), nt_m, len(miss) - nt_m,
                          nt_m / len(miss) if miss else np.nan])
        phat_margin[G] = curve
        phat_margin[G][-1] = nt_m / len(miss) if miss else np.nan
        # cumulative margin thresholds on other-present subset (and relative to all true ed10)
        for mthr in (0, 1, 2, 3, 4, 5, 6, 7, 8, 9):
            kept = [x for x in other if x["margin"] >= mthr]
            kt = sum(x["true"] for x in kept); kf = len(kept) - kt
            acc_rows.append([G, "margin_ge", mthr, n_other, n_true_other, n_other - n_true_other,
                             len(kept), kt, kf, kt / len(kept) if kept else np.nan,
                             kt / n_true_other if n_true_other else np.nan,
                             kf / (n_other - n_true_other) if (n_other - n_true_other) else np.nan])
        # MAPQ thresholds on all own<=10 contacts (mapq available for all)
        for mqthr in (0, 1, 2, 3, 5, 10, 20):
            kept = [x for x in ed10 if x["mapq"] >= mqthr]
            kt = sum(x["true"] for x in kept); kf = len(kept) - kt
            acc_rows.append([G, "mapq_ge", mqthr, n_tot, n_true_tot, n_tot - n_true_tot,
                             len(kept), kt, kf, kt / len(kept) if kept else np.nan,
                             kt / n_true_tot if n_true_tot else np.nan,
                             kf / (n_tot - n_true_tot) if (n_tot - n_true_tot) else np.nan])
        # mapq-bin calibration on all ed<=10
        for binlab in ["0", "1", "2", "3-9", "10-19", ">=20"]:
            sub = [x for x in ed10 if mapq_bin(x["mapq"]) == binlab]
            if not sub: continue
            phat_mapq.setdefault(G, {})[binlab] = sum(x["true"] for x in sub) / len(sub)
        # keep mapq missing? not present in wgh
        cal_rows.append([G, n_tot, n_true_tot, n_other, n_true_other, len(miss), nt_m])
        print(f"# calibration {G} done", flush=True)

    # ------------------------------------------------ technology accuracy/retention table
    tech_rows = []
    # Hi-C recomputed from wgh (same definitions as step4b: own<=10, other present)
    for G in GENOMES:
        tr = truth_wgh(G)
        other = [x for x in tr if x["edits"] <= 10 and x["has_other"]]
        n_tot = len(other); n_true = sum(x["true"] for x in other)
        for m in (1, 2, 3, 9):
            kept = [x for x in other if x["margin"] >= m]
            kt = sum(x["true"] for x in kept); kf = len(kept) - kt
            tech_rows.append([f"Hi-C {G}", "Hi-C", G, m, n_tot, n_true, n_tot - n_true, kt, kf,
                              kt / len(kept) if kept else np.nan,
                              1 - kt / n_true if n_true else np.nan, "recomputed from wgh"])
    # Pore-C, CiFi from committed step4b (truth tables not carried here; Lane C to verify)
    step4b = list(csv.DictReader(open(f"{REPO_FB}/step4b_margin_other.tsv"), delimiter="\t"))
    for r in step4b:
        if r["set"].startswith("Hi-C"):
            continue
        tech_rows.append([r["set"], r["tech"], r["genome"], int(r["margin"]), int(r["contacts"]),
                          int(r["true"]), int(r["false"]), int(r["kept_true"]), int(r["kept_false"]),
                          float(r["accuracy"]), float(r["lost_true_share"]),
                          "data/audit_sources/flank_bridge/step4b_margin_other.tsv"])
    # ------------------------------------------------ weighted contacts on real clean-arm flanks
    wc_rows = []
    for G in GENOMES:
        d = GenomeData(G, 50000)
        A = d.arm_setup(3)
        univ = A["karm"] & d.wfin
        exact = d.m_in & univ
        base = exact & d.RD & (d.m_ed <= 10) & ~d.m_ov & ~d.m_cp
        mdef = base & (d.m_mg >= 0)
        pM = phat_margin[G]          # margin -> p_true (Hi-C wgh, own<=10)
        pQ = phat_mapq[G]            # mapq bin -> p_true
        # per-contact calibrated probability arrays
        w_margin = np.zeros(d.nP)
        for k in range(d.nP):
            if base[k]:
                if d.m_mg[k] >= 0:
                    w_margin[k] = pM.get(int(d.m_mg[k]), pM[3])
                else:
                    w_margin[k] = pM[-1]
        w_mapq = np.zeros(d.nP)
        for k in range(d.nP):
            if base[k]:
                w_mapq[k] = pQ.get(mapq_bin(int(d.m_mq[k])), 0.0)
        schemes = [
            ("base_unweighted", base, None),
            ("margin_defined_unweighted", mdef, None),
            ("hard_margin_ge1", base & (d.m_mg >= 1), None),
            ("hard_margin_ge2", base & (d.m_mg >= 2), None),
            ("hard_margin_ge3", base & (d.m_mg >= 3), None),
            ("hard_margin_ge9", base & (d.m_mg >= 9), None),
            ("calibrated_margin_weighted_defined", mdef, w_margin),
            ("calibrated_margin_weighted_with_missing", base, w_margin),
            ("calibrated_mapq_weighted", base, w_mapq),
        ]
        for name, mask0, w in schemes:
            rho, M = fast_rho_mask(d, A, mask0, weights=w)
            n = int(mask0.sum())
            # mean placement probability over contacts (unweighted mean of per-contact p)
            if name.startswith("hard_margin"):
                # evaluate with margin p_hat; missing not in threshold
                pp = np.array([pM.get(int(x), pM[-1]) if x >= 0 else pM[-1] for x in d.m_mg[mask0]])
            elif "mapq" in name:
                pp = np.array([pQ.get(mapq_bin(int(x)), 0.0) for x in d.m_mq[mask0]])
            else:
                pp = w_margin[mask0]
            wc_rows.append([G, 50000, 3, name, n,
                            float(A["val"][np.nonzero(mask0 & A["karm"] & d.wfin)[0]].sum()),
                            rho, float(np.mean(pp)) if n else np.nan, float(np.sum(pp)) if n else np.nan])
        print(f"# weighted contacts {G} done", flush=True)

    write_tsv(f"{OUTDIR}/mapq_margin_overlap.tsv",
              ["genome", "res", "armset", "subset", "mapq_threshold", "margin_threshold",
               "n_subset", "n_mapq", "n_margin", "n_both", "retention_mapq", "retention_margin",
               "jaccard_overlap", "P_margin_given_mapq", "P_mapq_given_margin"], ov_rows)
    write_tsv(f"{OUTDIR}/conditional_retention_mapq_margin.tsv",
              ["genome", "res", "armset", "stratum_type", "stratum", "n",
               "frac_margin_ge1", "frac_margin_ge3", "frac_margin_ge9", "frac_margin_missing",
               "frac_mapq_ge2", "frac_mapq_ge10"], cond_rows)
    write_tsv(f"{OUTDIR}/mapq_margin_correlations.tsv",
              ["genome", "res", "armset", "subset", "n", "spearman_mapq_margin",
               "spearman_places_mapq_margin", "spearman_mapq_edits",
               "spearman_margin_edits", "spearman_places_mapq_edits",
               "spearman_mapq_places_mapq"], corr_rows)
    write_tsv(f"{OUTDIR}/margin_calibration_curve.tsv",
              ["genome", "group", "margin", "n", "n_true", "n_false", "p_true"], cal_curve)
    write_tsv(f"{OUTDIR}/calibration_human_hic.tsv",
              ["genome", "filter_type", "threshold", "n_total", "n_true_total", "n_false_total",
               "n_kept", "kept_true", "kept_false", "accuracy", "true_retention",
               "false_retention"], acc_rows)
    write_tsv(f"{OUTDIR}/accuracy_retention_margin_tech.tsv",
              ["set", "tech", "genome", "margin", "contacts_with_other", "true", "false",
               "kept_true", "kept_false", "accuracy", "lost_true_share", "source"], tech_rows)
    write_tsv(f"{OUTDIR}/weighted_contacts_flank.tsv",
              ["genome", "res", "armset", "scheme", "n_contacts", "total_val", "rho",
               "mean_placement_prob", "expected_true_contacts"], wc_rows)
    print("wrote mapq/margin/calibration tables")


if __name__ == "__main__":
    main()
