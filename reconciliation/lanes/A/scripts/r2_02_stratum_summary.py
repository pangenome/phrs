#!/usr/bin/env python3
"""Lane A round 2 step 2: similarity-contact association by distance window and
contact-quality stratum (places convention, six genomes, clean and all arms).

Strata cover all contacts, margin thresholds (>=1, >=2, >=3, >=9), MAPQ (0, >=1, >=2),
direction (same vs opposite telomere direction) and the joint well-placed /
ligation-compatible cells; arm-type composition is in the row table.

For each genome x window x arm set x stratum:
  - weighted arm-pair matrix as fb_m6b.py (50 kb balance weights, /(window lengths),
    averaged over ordered haplotype-end combinations) -> rho_weighted_full (zeros kept)
    and rho_weighted_nonzero
  - raw count arm-pair matrix (fb_pois.py count rows) -> rho_count_full / nonzero
  - occupancy, zero arm pairs, contacts, exposure-adjusted top/low class rate ratios,
    and n_genomes_positive across the six genomes.
Aggregates: mean_of_six (mean of per-genome rho values), summed_contacts (rho of the
contact matrices summed over the six genomes on the union arm-pair universe, as fb_m6b),
pooled_rows (rho over all genome x arm-pair rows).

Outputs:
  tables/r2_stratum_summary.tsv
  tables/r2_dir_mapq_margin_cells.tsv
  tables/r2_m6b_verify.tsv          comparison of clean margin 1/2/3/9 rows with m6b.tsv
"""
import csv, itertools, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUT = os.path.join(LANE, "tables")
sys.path.insert(0, HERE)
import r2_lib as L

STRATA = [
    ("all", lambda a: np.ones(len(a), bool)),
    ("margin_ge1", lambda a: a["mg"] >= 1),
    ("margin_ge2", lambda a: a["mg"] >= 2),
    ("margin_ge3", lambda a: a["mg"] >= 3),
    ("margin_ge9", lambda a: a["mg"] >= 9),
    ("mapq0", lambda a: a["mq"] == 0),
    ("mapq_ge1", lambda a: a["mq"] >= 1),
    ("mapq_ge2", lambda a: a["mq"] >= 2),
    ("dir_same", lambda a: a["dir"] == 1),
    ("dir_opp", lambda a: a["dir"] == 0),
    ("m3_mapq0", lambda a: (a["mg"] >= 3) & (a["mq"] == 0)),
    ("m3_mapq_ge1", lambda a: (a["mg"] >= 3) & (a["mq"] >= 1)),
    ("m3_mapq_ge2", lambda a: (a["mg"] >= 3) & (a["mq"] >= 2)),
    ("m3_dir_same", lambda a: (a["mg"] >= 3) & (a["dir"] == 1)),
    ("m3_dir_opp", lambda a: (a["mg"] >= 3) & (a["dir"] == 0)),
    ("m3_mapq_ge1_dir_same", lambda a: (a["mg"] >= 3) & (a["mq"] >= 1) & (a["dir"] == 1)),
    ("m3_mapq_ge1_dir_opp", lambda a: (a["mg"] >= 3) & (a["mq"] >= 1) & (a["dir"] == 0)),
    ("m3_mapq_ge2_dir_same", lambda a: (a["mg"] >= 3) & (a["mq"] >= 2) & (a["dir"] == 1)),
    ("m3_mapq_ge2_dir_opp", lambda a: (a["mg"] >= 3) & (a["mq"] >= 2) & (a["dir"] == 0)),
    ("m3_mapq0_dir_same", lambda a: (a["mg"] >= 3) & (a["mq"] == 0) & (a["dir"] == 1)),
    ("m3_mapq0_dir_opp", lambda a: (a["mg"] >= 3) & (a["mq"] == 0) & (a["dir"] == 0)),
    ("m9_mapq_ge1_dir_same", lambda a: (a["mg"] >= 9) & (a["mq"] >= 1) & (a["dir"] == 1)),
    ("m9_mapq_ge1_dir_opp", lambda a: (a["mg"] >= 9) & (a["mq"] >= 1) & (a["dir"] == 0)),
]

ROW_COLS = [
    "stat", "window", "armset", "stratum", "n_genomes", "n_arm_pairs_total",
    "n_contacts_pass", "n_contacts_weight", "n_nonzero_weighted", "n_nonzero_count",
    "zero_pairs_weighted", "zero_pairs_count", "occupancy_weighted", "occupancy_count",
    "rho_weighted_full", "rho_weighted_nonzero", "rho_count_full", "rho_count_nonzero",
    "rate_low", "rate_third", "rate_top", "ratio_top_low", "ratio_third_low",
    "n_genomes_positive_weighted", "n_genomes_positive_count",
]


def agg_from_arrays(sim, M, C, exp, cls):
    """Pooled statistics over stacked rows."""
    n = len(M)
    nz_w = M > 0; nz_c = C > 0
    rate = {}
    for c in ("low", "third", "top"):
        mc = cls == c
        e = float(exp[mc].sum())
        rate[c] = float(C[mc].sum()) / e if e > 0 else float("nan")
    return dict(
        n_arm_pairs=n, n_nonzero_weighted=int(nz_w.sum()), n_nonzero_count=int(nz_c.sum()),
        zero_pairs_weighted=int(n - nz_w.sum()), zero_pairs_count=int(n - nz_c.sum()),
        occupancy_weighted=(float(nz_w.sum()) / n if n else float("nan")),
        occupancy_count=(float(nz_c.sum()) / n if n else float("nan")),
        rho_weighted_full=L.spearman(sim, M),
        rho_weighted_nonzero=L.spearman(sim[nz_w], M[nz_w]),
        rho_count_full=L.spearman(sim, C),
        rho_count_nonzero=L.spearman(sim[nz_c], C[nz_c]),
        rate_low=rate["low"], rate_third=rate["third"], rate_top=rate["top"],
        ratio_top_low=(rate["top"] / rate["low"] if rate["low"] and rate["low"] > 0 else float("nan")),
        ratio_third_low=(rate["third"] / rate["low"] if rate["low"] and rate["low"] > 0 else float("nan")),
    )


def base_row(stat, wn, armset, sname, d, n_gen=1):
    r = dict(stat=stat, window=wn, armset=armset, stratum=sname,
             n_genomes=n_gen, n_arm_pairs_total=d.get("n_arm_pairs", 0),
             n_contacts_pass=d.get("n_contacts_pass", 0),
             n_contacts_weight=d.get("n_contacts_weight", 0),
             n_nonzero_weighted=d.get("n_nonzero_weighted", 0),
             n_nonzero_count=d.get("n_nonzero_count", 0),
             zero_pairs_weighted=d.get("zero_pairs_weighted", 0),
             zero_pairs_count=d.get("zero_pairs_count", 0),
             occupancy_weighted=d.get("occupancy_weighted", np.nan),
             occupancy_count=d.get("occupancy_count", np.nan),
             rho_weighted_full=d.get("rho_weighted_full", np.nan),
             rho_weighted_nonzero=d.get("rho_weighted_nonzero", np.nan),
             rho_count_full=d.get("rho_count_full", np.nan),
             rho_count_nonzero=d.get("rho_count_nonzero", np.nan),
             rate_low=d.get("rate_low", np.nan), rate_third=d.get("rate_third", np.nan),
             rate_top=d.get("rate_top", np.nan),
             ratio_top_low=d.get("ratio_top_low", np.nan),
             ratio_third_low=d.get("ratio_third_low", np.nan),
             n_genomes_positive_weighted=d.get("n_genomes_positive_weighted", ""),
             n_genomes_positive_count=d.get("n_genomes_positive_count", ""))
    return r


def fmt_row(r):
    out = []
    for c in ROW_COLS:
        v = r[c]
        if isinstance(v, (int, np.integer)):
            out.append(str(int(v)))
        elif isinstance(v, (float, np.floating)):
            out.append(L.fnum(v))
        else:
            out.append(str(v))
    return "\t".join(out)


def main():
    GDS = {g: L.GenomeData(g) for g in L.GEN}
    rows = []
    cell_rows = []
    verify_rows = []

    # arm-type / direction composition by genome and window (from raw places rows)
    for armset in ("clean", "all"):
        # union arm-pair universe for summed_contacts
        U = sorted(set().union(*[set(GDS[g].arm_set(armset)) for g in L.GEN]))
        ui = {a: i for i, a in enumerate(U)}
        UP = [(i, j) for i, j in itertools.combinations(range(len(U)), 2)
              if L.CH(U[i]) != L.CH(U[j]) and (U[i], U[j]) in L.D]
        up_idx = {(i, j): k for k, (i, j) in enumerate(UP)}
        up_sim = np.array([L.SIM[(U[i], U[j])] for i, j in UP], float)
        up_cls = np.array([L.sim_class(s) for s in up_sim])
        up_exp = np.zeros(len(UP), float)
        # per-genome pair -> union pair map
        g2u = {}
        gviews = {}
        for g in L.GEN:
            gd = GDS[g]
            arms_sel = gd.arm_set(armset)
            vw = gd.view(arms_sel)
            gviews[g] = (gd, vw)
            mp = -np.ones(len(gd.pairs), int)
            for k, (i, j) in enumerate(gd.pairs):
                a, b = gd.arms[i], gd.arms[j]
                if a in ui and b in ui:
                    ia, ib = ui[a], ui[b]
                    key = (min(ia, ib), max(ia, ib))
                    if key in up_idx:
                        mp[k] = up_idx[key]
            g2u[g] = mp
            vvalid = mp[vw["idx"]] >= 0
            np.add.at(up_exp, mp[vw["idx"][vvalid]], vw["exp"][vvalid])

        for wn in L.WINDOWS:
            per_g = {}
            mats = {}
            for g in L.GEN:
                gd, vw = gviews[g]
                per_g[g] = {}
                mats[g] = {}
                for sname, cond in STRATA:
                    st = gd.stats(vw, wn, cond)
                    per_g[g][sname] = st
                    mats[g][sname] = (vw["sim"], st["_M"], st["_C"], vw["exp"], vw["cls"])
            for sname, _ in STRATA:
                for g in L.GEN:
                    st = per_g[g][sname]
                    rows.append(base_row(g, wn, armset, sname, st, n_gen=1))
                # mean_of_six
                def mean_of(key):
                    vals = [per_g[g][sname][key] for g in L.GEN]
                    return float(np.nanmean(vals))
                cnt_keys = ("n_contacts_pass", "n_contacts_weight", "n_arm_pairs",
                            "n_nonzero_weighted", "n_nonzero_count",
                            "zero_pairs_weighted", "zero_pairs_count")
                d = {k: sum(per_g[g][sname][k] for g in L.GEN) for k in cnt_keys}
                for k in ("occupancy_weighted", "occupancy_count", "rho_weighted_full",
                          "rho_weighted_nonzero", "rho_count_full", "rho_count_nonzero",
                          "rate_low", "rate_third", "rate_top", "ratio_top_low",
                          "ratio_third_low"):
                    d[k] = mean_of(k)
                d["n_genomes_positive_weighted"] = int(sum(
                    np.isfinite(per_g[g][sname]["rho_weighted_full"]) and
                    per_g[g][sname]["rho_weighted_full"] > 0 for g in L.GEN))
                d["n_genomes_positive_count"] = int(sum(
                    np.isfinite(per_g[g][sname]["rho_count_full"]) and
                    per_g[g][sname]["rho_count_full"] > 0 for g in L.GEN))
                rows.append(base_row("mean_of_six", wn, armset, sname, d, n_gen=6))

                # pooled_rows
                sims, Mw, Cw, exps, clss = [], [], [], [], []
                for g in L.GEN:
                    s, m, c, e, cl = mats[g][sname]
                    sims.append(s); Mw.append(m); Cw.append(c); exps.append(e); clss.append(cl)
                sim = np.concatenate(sims); M = np.concatenate(Mw); C = np.concatenate(Cw)
                exp = np.concatenate(exps); cls = np.concatenate(clss)
                d = agg_from_arrays(sim, M, C, exp, cls)
                d["n_contacts_pass"] = sum(per_g[g][sname]["n_contacts_pass"] for g in L.GEN)
                d["n_contacts_weight"] = sum(per_g[g][sname]["n_contacts_weight"] for g in L.GEN)
                d["n_genomes_positive_weighted"] = int(sum(
                    np.isfinite(per_g[g][sname]["rho_weighted_full"]) and
                    per_g[g][sname]["rho_weighted_full"] > 0 for g in L.GEN))
                d["n_genomes_positive_count"] = int(sum(
                    np.isfinite(per_g[g][sname]["rho_count_full"]) and
                    per_g[g][sname]["rho_count_full"] > 0 for g in L.GEN))
                rows.append(base_row("pooled_rows", wn, armset, sname, d, n_gen=6))

                # summed_contacts over union arm pairs
                Sw = np.zeros(len(UP), float); Sc = np.zeros(len(UP), float)
                for g in L.GEN:
                    gd = gviews[g][0]; vw = gviews[g][1]
                    s, m, c, e, cl = mats[g][sname]
                    mp = g2u[g][vw["idx"]]
                    ok = mp >= 0
                    np.add.at(Sw, mp[ok], m[ok])
                    np.add.at(Sc, mp[ok], c[ok])
                nz_w = Sw > 0; nz_c = Sc > 0
                rate = {}
                for cc in ("low", "third", "top"):
                    mc = up_cls == cc
                    e = float(up_exp[mc].sum())
                    rate[cc] = float(Sc[mc].sum()) / e if e > 0 else float("nan")
                d = dict(
                    n_arm_pairs=len(UP), n_contacts_pass=sum(per_g[g][sname]["n_contacts_pass"] for g in L.GEN),
                    n_contacts_weight=sum(per_g[g][sname]["n_contacts_weight"] for g in L.GEN),
                    n_nonzero_weighted=int(nz_w.sum()), n_nonzero_count=int(nz_c.sum()),
                    zero_pairs_weighted=int(len(UP) - nz_w.sum()),
                    zero_pairs_count=int(len(UP) - nz_c.sum()),
                    occupancy_weighted=float(nz_w.sum()) / len(UP),
                    occupancy_count=float(nz_c.sum()) / len(UP),
                    rho_weighted_full=L.spearman(up_sim, Sw),
                    rho_weighted_nonzero=L.spearman(up_sim[nz_w], Sw[nz_w]),
                    rho_count_full=L.spearman(up_sim, Sc),
                    rho_count_nonzero=L.spearman(up_sim[nz_c], Sc[nz_c]),
                    rate_low=rate["low"], rate_third=rate["third"], rate_top=rate["top"],
                    ratio_top_low=(rate["top"] / rate["low"] if rate["low"] and rate["low"] > 0 else float("nan")),
                    ratio_third_low=(rate["third"] / rate["low"] if rate["low"] and rate["low"] > 0 else float("nan")),
                    n_genomes_positive_weighted=int(sum(
                        np.isfinite(per_g[g][sname]["rho_weighted_full"]) and
                        per_g[g][sname]["rho_weighted_full"] > 0 for g in L.GEN)),
                    n_genomes_positive_count=int(sum(
                        np.isfinite(per_g[g][sname]["rho_count_full"]) and
                        per_g[g][sname]["rho_count_full"] > 0 for g in L.GEN)),
                )
                rows.append(base_row("summed_contacts", wn, armset, sname, d, n_gen=6))

            # cell table: margin bin x MAPQ bin x direction for clean and all arms
            for g in L.GEN:
                gd, vw = gviews[g]
                arr = gd.contact[wn]
                m_arm = (vw["local"][arr["k"]] >= 0) if len(arr) else np.array([], bool)
                a = arr[m_arm]
                if not len(a):
                    continue
                for mg_lab, mm in (("0", a["mg"] == 0), ("1", a["mg"] == 1),
                                   ("2", a["mg"] == 2),
                                   ("3-8", (a["mg"] >= 3) & (a["mg"] <= 8)),
                                   ("9", a["mg"] == 9)):
                    for mq_lab, qm in (("0", a["mq"] == 0), ("1", a["mq"] == 1),
                                       (">=2", a["mq"] >= 2)):
                        for d_lab, dm in (("0", a["dir"] == 0), ("1", a["dir"] == 1)):
                            m = mm & qm & dm
                            n = int(m.sum())
                            if n == 0:
                                continue
                            loc = vw["local"][a["k"][m]]
                            fin = a["fin"][m]
                            wsum = float(a["w"][m][fin].sum())
                            Msum = float((np.bincount(loc[fin], weights=a["w"][m][fin],
                                                     minlength=vw["n_pairs"]) / vw["div"]).sum())
                            cell_rows.append(dict(
                                genome=g, window=wn, armset=armset, margin_bin=mg_lab,
                                mapq_bin=mq_lab, same_direction=d_lab, n_contacts=n,
                                n_weight_finite=int(fin.sum()),
                                n_nonzero_pairs=int(len(set(loc.tolist()))),
                                weight_sum=L.fnum(wsum), matrix_sum=L.fnum(Msum)))
            print("done", armset, wn, "rows", len(rows), flush=True)

    with open(f"{OUT}/r2_stratum_summary.tsv", "w") as f:
        f.write("\t".join(ROW_COLS) + "\n")
        for r in rows:
            f.write(fmt_row(r) + "\n")
    ccols = ["genome", "window", "armset", "margin_bin", "mapq_bin", "same_direction",
             "n_contacts", "n_weight_finite", "n_nonzero_pairs", "weight_sum", "matrix_sum"]
    with open(f"{OUT}/r2_dir_mapq_margin_cells.tsv", "w") as f:
        f.write("\t".join(ccols) + "\n")
        for r in cell_rows:
            f.write("\t".join(str(r[c]) for c in ccols) + "\n")

    # verify against m6b clean (=main) margin 1,2,3,9 for 0-100 and 100-600 kb
    V = {}
    for r in rows:
        if r["armset"] == "clean" and r["stratum"].startswith("margin_ge"):
            m = int(r["stratum"].replace("margin_ge", ""))
            if m in (1, 2, 3, 9) and r["stat"] in L.GEN + ("mean_of_six", "summed_contacts"):
                V[(r["window"], m, r["stat"])] = r
    m6 = {}
    with open(f"{L.FB}/tables/m6b.tsv") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            if x["armset"] == "main":
                m6[(x["window"], int(x["margin"]), x["statistic"])] = float(x["rho"])
    with open(f"{OUT}/r2_m6b_verify.tsv", "w") as f:
        f.write("window\tmargin\tstatistic\tm6b_rho\tr2_rho\tdiff\n")
        for k in sorted(m6):
            if k in V:
                rv = V[k]["rho_weighted_full"]
                f.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{m6[k]:.6g}\t{rv:.6g}\t{rv - m6[k]:.3g}\n")
    print("wrote", len(rows), "stratum rows;", len(cell_rows), "cell rows")


if __name__ == "__main__":
    main()
