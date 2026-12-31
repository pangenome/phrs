#!/usr/bin/env python3
"""Lane D: matched non-subtelomeric duplication (SD) control—overlap and statistics.

Reads the matched-SD selection tables (PHR locus pairs and their matched controls, caliper
0.25/0.5) and the per-pair similarity/contact tables produced by sd_contact_correlation.py
(certain/in/{genome}_c0.25_{hic,porec}_50000.pairs.tsv). Quantifies:
  - how many PHR locus pairs actually found controls (and control distribution),
  - how many of those PHR pairs and controls have scored contact pairs,
  - matching balance on identity, log10 length, log2 partner chromosomes for the *matched*
    PHR pairs vs controls,
  - Spearman rho and categorical (top quarter / third / lower) contact contrast for the
    matched PHR subset vs matched controls, with paired group bootstrap and locus bootstrap.
Outputs:
  tables/matched_sd_overlap.tsv
  tables/matched_sd_stats.tsv
  tables/matched_sd_balance.tsv
"""
import collections, csv, gzip, itertools, math, os, re, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = "/home/erikg/phrs"
CERT = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/certain/in"
MSD = f"{ROOT}/paper_prep/_brainstorming/matched_sd_control"
OUT = f"{ROOT}/reconciliation/lanes/D/tables"
SEED = 20261235


def parse_locus(name: str):
    # L1#0#chr1:2-210445  or L1#0#chr1_MATERNAL:2-212684
    m = re.search(r"#([^#]+):(\d+)-(\d+)$", name)
    if not m:
        raise ValueError(name)
    c, s, e = m.group(1), int(m.group(2)), int(m.group(3))
    return (c, s - 1, e)  # pansn start is 1-based, select table uses 0-based BED


def read_select(path):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    by_key = {}
    phr_rows = []
    ctl_rows = []
    for r in rows:
        a = (r["chrA"], int(r["startA"]), int(r["endA"]))
        b = (r["chrB"], int(r["startB"]), int(r["endB"]))
        k = tuple(sorted((a, b)))
        rec = dict(r)
        rec["_key"] = k
        rec["_a"] = a; rec["_b"] = b
        if r["set"] == "PHR":
            phr_rows.append(rec)
            by_key[("PHR", k)] = rec
        else:
            ctl_rows.append(rec)
            by_key[("control", k)] = rec
    return rows, phr_rows, ctl_rows, by_key


def read_contact(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            a = parse_locus(r["locus_a"]); b = parse_locus(r["locus_b"])
            rows.append(dict(set=r["set"], key=tuple(sorted((a, b))),
                             jaccard=float(r["jaccard"]), contact=float(r["contact_norm"]),
                             valid_bins=int(r["valid_bins"]), locus_a=r["locus_a"], locus_b=r["locus_b"]))
    return rows


def features(r):
    return (float(r["identity"]), math.log10(float(r["aln_len"])),
            math.log2((float(r["partner_chrsA"]) + float(r["partner_chrsB"])) / 2))


def smd(a, b, ref_sd):
    return (np.mean(b) - np.mean(a)) / ref_sd if ref_sd > 0 else np.nan


def rho_ci(pairs, nboot=1000, seed=SEED):
    """Spearman rho on pairs (j, c) with pair bootstrap CI (and non-zero subset)."""
    arr = np.array([[p[0], p[1]] for p in pairs], float)
    if len(arr) < 3:
        return dict(n=len(arr), rho=np.nan, lo=np.nan, hi=np.nan, n_nz=0, rho_nz=np.nan)
    r = float(spearmanr(arr[:, 0], arr[:, 1])[0])
    nz = arr[arr[:, 0] > 0]
    rnz = float(spearmanr(nz[:, 0], nz[:, 1])[0]) if len(nz) >= 3 else np.nan
    rng = np.random.default_rng(seed)
    boot = []
    for _ in range(nboot):
        idx = rng.integers(0, len(arr), len(arr))
        a = arr[idx]
        if len(a) >= 3 and np.std(a[:, 0]) > 0 and np.std(a[:, 1]) > 0:
            boot.append(float(spearmanr(a[:, 0], a[:, 1])[0]))
    lo, hi = np.percentile(boot, [2.5, 97.5]) if len(boot) > 10 else (np.nan, np.nan)
    return dict(n=len(arr), rho=r, lo=float(lo), hi=float(hi), n_nz=int(len(nz)), rho_nz=rnz)


def categorical_contrast(pairs, cuts=None):
    arr = np.array([[p[0], p[1]] for p in pairs], float)
    if len(arr) < 10:
        return {}
    nz = arr[arr[:, 0] > 0]
    if len(nz) >= 8:
        c2, c3 = np.quantile(nz[:, 0], [.5, .75])
    else:
        c2, c3 = np.nan, np.nan
    out = dict(q50=float(c2), q75=float(c3))
    for lab, m in (("low", arr[:, 0] <= c2), ("third", (arr[:, 0] > c2) & (arr[:, 0] <= c3)),
                   ("top", arr[:, 0] > c3)):
        if m.sum() > 0:
            out[f"n_{lab}"] = int(m.sum())
            out[f"mean_contact_{lab}"] = float(arr[m, 1].mean())
    if out.get("mean_contact_low", 0) > 0:
        out["top_low_ratio"] = out["mean_contact_top"] / out["mean_contact_low"]
    return out


def main():
    # selection / matching overlap
    sel_specs = [
        ("CHM13", "0.25", f"{MSD}/final33/chm13_msd_cen_c0.25.pairs.tsv"),
        ("CHM13", "0.5", f"{MSD}/final33/chm13_msd_cen_c0.5.pairs.tsv"),
        ("HG002", "0.25", f"{MSD}/hg002_msd_cen_c0.25.pairs.tsv"),
        ("HG002", "0.5", f"{MSD}/hg002_msd_cen_c0.5.pairs.tsv"),
    ]
    ov_rows = []
    bal_rows = []
    sel = {}
    for g, cal, path in sel_specs:
        if not os.path.exists(path):
            print("missing", path); continue
        rows, phr, ctl, bykey = read_select(path)
        n_phr = len(phr); used = {r["phr_pair"] for r in ctl}
        per = collections.Counter(r["phr_pair"] for r in ctl)
        dist = collections.Counter(per.get(r["phr_pair"], 0) for r in phr)
        # features and fair balance: matched PHR (found >=1 control) vs their controls
        fp = {r["phr_pair"]: features(r) for r in phr}
        fc = [features(r) for r in ctl]
        matched_ids = [r["phr_pair"] for r in phr if per.get(r["phr_pair"], 0) > 0]
        mp = np.array([fp[i] for i in matched_ids]) if matched_ids else np.zeros((0, 3))
        cc = np.array(fc) if fc else np.zeros((0, 3))
        sd_p = np.std(mp, axis=0, ddof=1) if len(mp) > 1 else np.ones(3)
        if len(mp) > 0 and len(cc) > 0:
            smds = [smd(mp[:, j], cc[:, j], sd_p[j]) for j in range(3)]
        else:
            smds = [np.nan] * 3
        bal_rows.append(dict(genome=g, caliper=cal, n_PHR_pairs=n_phr, n_matched_PHR=len(matched_ids),
                             n_controls=len(ctl), n_unmatched_PHR=n_phr - len(matched_ids),
                             n_controls_per_PHR_0=dist.get(0, 0), n_controls_per_PHR_1=dist.get(1, 0),
                             n_controls_per_PHR_2=dist.get(2, 0), n_controls_per_PHR_3=dist.get(3, 0),
                             identity_matchedPHR=float(mp[:, 0].mean()) if len(mp) else np.nan,
                             identity_control=float(cc[:, 0].mean()) if len(cc) else np.nan,
                             loglen_matchedPHR=float(mp[:, 1].mean()) if len(mp) else np.nan,
                             loglen_control=float(cc[:, 1].mean()) if len(cc) else np.nan,
                             logcopies_matchedPHR=float(mp[:, 2].mean()) if len(mp) else np.nan,
                             logcopies_control=float(cc[:, 2].mean()) if len(cc) else np.nan,
                             smd_identity=smds[0], smd_loglen=smds[1], smd_logcopies=smds[2]))
        # unmatched PHR feature means
        unm = np.array([fp[i] for i in fp if per.get(i, 0) == 0]) if n_phr - len(matched_ids) else np.zeros((0, 3))
        ov_rows.append(dict(genome=g, caliper=cal, source="select", n_rows=len(rows),
                            n_PHR_pairs_total=n_phr, n_PHR_pairs_with_control=len(matched_ids),
                            n_controls_total=len(ctl), n_PHR_pairs_with_contact=np.nan,
                            n_contact_rows_PHR=np.nan, n_contact_rows_control=np.nan,
                            n_controls_with_contact=np.nan, n_matched_PHR_with_both_contact=np.nan,
                            identity_matchedPHR=float(mp[:, 0].mean()) if len(mp) else np.nan,
                            identity_unmatchedPHR=float(unm[:, 0].mean()) if len(unm) else np.nan,
                            identity_controls=float(cc[:, 0].mean()) if len(cc) else np.nan))
        sel[(g, cal)] = (rows, phr, ctl, bykey)

    # contact-scored pairs and mapping to selection
    contact_specs = [
        ("CHM13", "0.25", "hic", f"{CERT}/chm13_c0.25_hic_50000.pairs.tsv"),
        ("HG002", "0.25", "hic", f"{CERT}/hg002_c0.25_hic_50000.pairs.tsv"),
        ("HG002", "0.25", "porec", f"{CERT}/hg002_c0.25_porec_50000.pairs.tsv"),
    ]
    stat_rows = []
    for g, cal, assay, path in contact_specs:
        if not os.path.exists(path):
            print("missing", path); continue
        rows, phr, ctl, bykey = sel[(g, cal)]
        contact = read_contact(path)
        # map contact rows to selection keys
        by_sel = {}
        for r in phr:
            by_sel[("PHR", r["_key"])] = r
        for r in ctl:
            by_sel[("control", r["_key"])] = r
        mapped = []
        for c in contact:
            k = c["key"]
            # control selection keys are stored as (chrA.., chrB..) ordered by file; sorted key compares
            rec = by_sel.get((c["set"], k))
            c2 = dict(c); c2["sel"] = rec
            mapped.append(c2)
        # contact row counts and overlap
        sel_phr_keys = {r["_key"] for r in phr}
        sel_ctl_keys = {r["_key"] for r in ctl}
        cont_phr_keys = {c["key"] for c in contact if c["set"] == "PHR"}
        cont_ctl_keys = {c["key"] for c in contact if c["set"] == "control"}
        phr_with_contact = sel_phr_keys & cont_phr_keys
        ctl_with_contact = sel_ctl_keys & cont_ctl_keys
        # matched PHR keys that have their own PHR contact and >=1 control contact
        parent_of_ctl = {}
        for r in ctl:
            parent_of_ctl[r["_key"]] = r["phr_pair"]
        phr_key_by_id = {r["phr_pair"]: r["_key"] for r in phr}
        matched_ids_contact = []
        for pid, k in phr_key_by_id.items():
            if k not in cont_phr_keys:
                continue
            cuts = [q for q, par in parent_of_ctl.items() if par == pid and q in cont_ctl_keys]
            if cuts:
                matched_ids_contact.append(pid)
        ov_rows.append(dict(genome=g, caliper=cal, source=f"contact_{assay}", n_rows=len(contact),
                            n_PHR_pairs_total=len(phr), n_PHR_pairs_with_control=len(matched_ids_contact),
                            n_controls_total=len(ctl), n_PHR_pairs_with_contact=len(phr_with_contact),
                            n_contact_rows_PHR=sum(c["set"] == "PHR" for c in contact),
                            n_contact_rows_control=sum(c["set"] == "control" for c in contact),
                            n_controls_with_contact=len(ctl_with_contact),
                            n_matched_PHR_with_both_contact=len(matched_ids_contact),
                            identity_matchedPHR=np.nan, identity_unmatchedPHR=np.nan, identity_controls=np.nan))

        def pairs_for_contact(subset):
            out = []
            for c in contact:
                if c["sel"] is not None:
                    out.append((c["jaccard"], c["contact"]))
            return out
        # all scored pairs and matched select pairs
        all_phr_pairs = [(c["jaccard"], c["contact"]) for c in contact if c["set"] == "PHR"]
        all_ctl_pairs = [(c["jaccard"], c["contact"]) for c in contact if c["set"] == "control"]
        matched_phr_keys = set()
        for pid in matched_ids_contact:
            matched_phr_keys.add(phr_key_by_id[pid])
        # controls belonging to phrs that have both contact
        matched_ctl_keys = set()
        for r in ctl:
            if r["phr_pair"] in matched_ids_contact and r["_key"] in cont_ctl_keys:
                matched_ctl_keys.add(r["_key"])
        m_phr_pairs = [(c["jaccard"], c["contact"]) for c in contact if c["set"] == "PHR" and c["key"] in matched_phr_keys]
        m_ctl_pairs = [(c["jaccard"], c["contact"]) for c in contact if c["set"] == "control" and c["key"] in matched_ctl_keys]
        def addstat(label, pairs, seed):
            r = rho_ci(pairs, seed=seed)
            cc = categorical_contrast(pairs)
            stat_rows.append(dict(genome=g, caliper=cal, assay=assay, set=label, **r, **cc))
        addstat("all_PHR_contact_pairs", all_phr_pairs, SEED)
        addstat("all_control_contact_pairs", all_ctl_pairs, SEED + 1)
        addstat("matched_PHR_contact_pairs", m_phr_pairs, SEED + 2)
        addstat("matched_control_contact_pairs", m_ctl_pairs, SEED + 3)
        # paired group bootstrap: difference rho(PHR) - rho(control) resampling matched PHR groups
        rng = np.random.default_rng(SEED + 4)
        groups = []
        phr_by_key = {c["key"]: c for c in contact if c["set"] == "PHR"}
        ctl_by_key = {c["key"]: c for c in contact if c["set"] == "control"}
        for pid in matched_ids_contact:
            pk = phr_key_by_id[pid]
            pr = phr_by_key[pk]
            crs = [ctl_by_key[r["_key"]] for r in ctl if r["phr_pair"] == pid and r["_key"] in ctl_by_key]
            if crs:
                groups.append((pr, crs))
        if len(groups) >= 5:
            def diff_rho(grp):
                p = [(x["jaccard"], x["contact"]) for x, _ in grp]
                q = [(y["jaccard"], y["contact"]) for _, cs in grp for y in cs]
                r1 = spearmanr([z[0] for z in p], [z[1] for z in p])[0] if len(p) >= 3 else np.nan
                r0 = spearmanr([z[0] for z in q], [z[1] for z in q])[0] if len(q) >= 3 else np.nan
                return r1 - r0
            obs = diff_rho(groups)
            boot = []
            for _ in range(1000):
                idx = rng.integers(0, len(groups), len(groups))
                boot.append(diff_rho([groups[i] for i in idx]))
            boot = np.array(boot, float)
            boot = boot[np.isfinite(boot)]
            stat_rows.append(dict(genome=g, caliper=cal, assay=assay,
                                  set="matched_PHR_minus_control_paired_rho",
                                  n=len(groups), rho=float(obs),
                                  lo=float(np.percentile(boot, 2.5)) if len(boot) else np.nan,
                                  hi=float(np.percentile(boot, 97.5)) if len(boot) else np.nan,
                                  n_nz=len(matched_ctl_keys), rho_nz=np.nan,
                                  note=f"paired group bootstrap over {len(groups)} PHR groups with contact+control contact"))
        print(g, cal, assay, "PHR", len(all_phr_pairs), "control", len(all_ctl_pairs),
              "matched PHR", len(m_phr_pairs), "matched control", len(m_ctl_pairs),
              "groups", len(groups), flush=True)
    pd.DataFrame(ov_rows).to_csv(f"{OUT}/matched_sd_overlap.tsv", sep="\t", index=False)
    pd.DataFrame(bal_rows).to_csv(f"{OUT}/matched_sd_balance.tsv", sep="\t", index=False)
    pd.DataFrame(stat_rows).to_csv(f"{OUT}/matched_sd_stats.tsv", sep="\t", index=False)
    print("wrote matched_sd_* tables")


if __name__ == "__main__":
    main()
