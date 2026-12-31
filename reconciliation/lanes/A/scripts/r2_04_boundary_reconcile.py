#!/usr/bin/env python3
"""Lane A round 2 step 4: reconcile the HiC-Pro-pair boundary with the re-aligned
(places) boundary by read ID for CHM13 and HG002.

Compares, on the matched reads (present in both pairs_flank_<G>.v3.tsv.gz and
places.tsv.gz), which contacts are inside the exact 100-kb flank window under the
HiC-Pro 5' positions versus the re-aligned midpoint distances, for margins 0,1,2,3,9
and clean/all arm sets.  Also verifies the unfiltered HiC-Pro exact-window clean-arm
rho against Lane C's cleanarm_sensitivity values and records every boundary-crossing
read with both placements.

Outputs:
  tables/r2_boundary_summary.tsv
  tables/r2_boundary_convention_compare.tsv
  tables/r2_boundary_reconcile_reads.tsv
  tables/r2_cleanarm_convention_verify.tsv
"""
import collections, csv, gzip, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUT = os.path.join(LANE, "tables")
sys.path.insert(0, HERE)
import r2_lib as L

GEN2 = ("CHM13", "HG002")


def load_pairs_flank(gd):
    """All pairs_flank rows with their ends mapped to gd arms and 0-100 exact status."""
    rows = []
    with gzip.open(f"{L.FB}/step3/pairs_flank_{gd.g}.v3.tsv.gz", "rt") as f:
        for l in f:
            rd, e1, c1, p1, e2, c2, p2, mq1, mq2 = l.rstrip("\n").split("\t")
            p1 = int(p1); p2 = int(p2)
            if e1 not in gd.fl or e2 not in gd.fl:
                rows.append(dict(rd=rd, valid=False))
                continue
            a, b = gd.fl[e1]["arm"], gd.fl[e2]["arm"]
            if a not in gd.ai or b not in gd.ai or a == b or L.CH(a) == L.CH(b):
                rows.append(dict(rd=rd, valid=False))
                continue
            k = gd.pair_index.get((gd.ai[a], gd.ai[b]))
            if k is None:
                rows.append(dict(rd=rd, valid=False))
                continue
            f1, f2 = gd.fl[e1], gd.fl[e2]
            hic_in = (f1["lo"] <= p1 < f1["hi"]) and (f2["lo"] <= p2 < f2["hi"])
            w1 = gd.Wt.get((c1, ((p1 - 1) // 50000) * 50000), np.nan)
            w2 = gd.Wt.get((c2, ((p2 - 1) // 50000) * 50000), np.nan)
            fin = not (np.isnan(w1) or np.isnan(w2))
            wh = w1 * w2 / (gd.sz[e1] + gd.sz[e2]) if fin else 0.0
            rows.append(dict(rd=rd, valid=True, e1=e1, e2=e2, a=a, b=b, k=k,
                             p1=p1, p2=p2, mq_hic=min(int(mq1), int(mq2)),
                             hic_in=hic_in, hic_fin=fin, hic_w=wh,
                             hic_da=abs(p1 - f1["e"]), hic_db=abs(p2 - f2["e"])))
    return rows


def load_places_subset(g, ids):
    out = {}
    with gzip.open(f"{L.NEI}/{g}.places.tsv.gz", "rt") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            if x["read"] in ids:
                out[x["read"]] = x
    return out


def places_weight(gd, x):
    e1, e2 = x["end_a"], x["end_b"]
    if e1 not in gd.fl or e2 not in gd.fl:
        return None
    f1, f2 = gd.fl[e1], gd.fl[e2]
    da, db = int(x["distance_a"]), int(x["distance_b"])
    p1 = f1["e"] - da if f1["q"] else f1["e"] + da
    p2 = f2["e"] - db if f2["q"] else f2["e"] + db
    w1 = gd.Wt.get((f1["c"], ((p1 - 1) // 50000) * 50000), np.nan)
    w2 = gd.Wt.get((f2["c"], ((p2 - 1) // 50000) * 50000), np.nan)
    fin = not (np.isnan(w1) or np.isnan(w2))
    return (w1 * w2 / (gd.sz[e1] + gd.sz[e2]) if fin else 0.0), fin


def window_of(da, db):
    for wn, (lo, hi) in L.WINDOWS.items():
        if lo <= da < hi and lo <= db < hi:
            return wn
    if (da < 100000) != (db < 100000):
        return "split_100kb"
    return "outside_all"


def matrix_rho(gd, vw, rows, weight_key, fin_key):
    """Weighted arm matrix rho on the matched-read row subset, fb_m6b normalisation."""
    M = np.zeros(len(gd.pairs), float)
    for r in rows:
        if r[fin_key]:
            M[r["k"]] += r[weight_key]
    M = M / gd.div
    return L.spearman(vw["sim"], M[vw["idx"]])


def main():
    summary_rows = []
    compare_rows = []
    read_rows = []
    verify_rows = []
    # round-1 HiC-Pro series reference
    sref = {}
    for r in csv.DictReader(open(f"{LANE}/tables/series_bridge.tsv"), delimiter="\t"):
        if r["res"] == "50000":
            sref[(r["genome"], r["armset"], r["step"])] = float(r["rho"])

    for g in GEN2:
        gd = L.GenomeData(g, load_contacts=False)
        pf = load_pairs_flank(gd)
        ids = {r["rd"] for r in pf if r.get("valid")}
        pl = load_places_subset(g, ids)
        cats = collections.Counter()
        matched = []
        for r in pf:
            if not r.get("valid"):
                cats["invalid_or_same_chrom"] += 1
                continue
            if r["rd"] not in pl:
                cats["not_in_places"] += 1
                continue
            x = pl[r["rd"]]
            cats["matched"] += 1
            if {r["a"], r["b"]} != {L.ARM(x["end_a"]), L.ARM(x["end_b"])}:
                cats["end_or_arm_mismatch"] += 1
                continue
            if int(x["mapq"]) != r["mq_hic"]:
                cats["mapq_mismatch"] += 1
            da, db = int(x["distance_a"]), int(x["distance_b"])
            wp, finp = places_weight(gd, x)
            m = dict(r)
            m.update(pl_end_a=x["end_a"], pl_end_b=x["end_b"], pl_da=da, pl_db=db,
                     pl_in=(da < 100000 and db < 100000),
                     pl_win=window_of(da, db),
                     margin=min(int(x["other_a"]), int(x["other_b"])),
                     mapq_pl=int(x["mapq"]), dir=int(x["same_direction"]),
                     edits_a=int(x["edits_a"]), edits_b=int(x["edits_b"]),
                     pl_w=wp, pl_fin=finp)
            matched.append(m)
        summary_rows.append(dict(
            genome=g, pairs_flank_total=len(pf),
            valid_interchrom=sum(1 for r in pf if r.get("valid")),
            matched=len(matched), not_in_places=cats["not_in_places"],
            invalid_or_same_chrom=cats["invalid_or_same_chrom"],
            end_or_arm_mismatch=cats["end_or_arm_mismatch"],
            mapq_mismatch=cats["mapq_mismatch"],
            hic_in_all=sum(1 for r in pf if r.get("valid") and r["hic_in"]),
            hic_in_matched=sum(1 for r in matched if r["hic_in"]),
            places_in_matched=sum(1 for r in matched if r["pl_in"]),
            both_in=sum(1 for r in matched if r["hic_in"] and r["pl_in"]),
            hic_only=sum(1 for r in matched if r["hic_in"] and not r["pl_in"]),
            places_only=sum(1 for r in matched if r["pl_in"] and not r["hic_in"]),
        ))
        print(g, "pairs_flank", len(pf), "matched", len(matched),
              "hic_in(all/matched)", summary_rows[-1]["hic_in_all"], summary_rows[-1]["hic_in_matched"],
              "places_in", summary_rows[-1]["places_in_matched"], flush=True)

        # boundary-crossing reads (all armsets, all margins)
        boundary = []
        for r in matched:
            if r["hic_in"] != r["pl_in"]:
                a, b = r["a"], r["b"]
                clean_pair = (a in gd.clean and b in gd.clean)
                boundary.append(dict(
                    genome=g, read=r["rd"], arm_a=a, arm_b=b,
                    clean_pair=int(clean_pair),
                    excluded_arm=",".join(sorted({x for x in (a, b) if x in gd.excluded})),
                    margin=r["margin"], same_direction=r["dir"],
                    mapq_hic=r["mq_hic"], mapq_places=r["mapq_pl"],
                    edits_a=r["edits_a"], edits_b=r["edits_b"],
                    hic_pos_a=r["p1"], hic_pos_b=r["p2"],
                    edge_a=gd.fl[r["e1"]]["e"], edge_b=gd.fl[r["e2"]]["e"],
                    hic_dist_a=r["hic_da"], hic_dist_b=r["hic_db"],
                    places_dist_a=r["pl_da"], places_dist_b=r["pl_db"],
                    delta_dist_a=r["pl_da"] - r["hic_da"],
                    delta_dist_b=r["pl_db"] - r["hic_db"],
                    hic_in=int(r["hic_in"]), places_in=int(r["pl_in"]),
                    places_window=r["pl_win"],
                    similarity=L.fnum(gd.sim[r["k"]]),
                    sim_class=L.sim_class(gd.sim[r["k"]]),
                    hic_weight=L.fnum(r["hic_w"] if r["hic_fin"] else float("nan")),
                    places_weight=L.fnum(r["pl_w"] if r["pl_fin"] else float("nan")),
                    category=("hic_in_places_out" if r["hic_in"] else "places_in_hic_out")))
        boundary.sort(key=lambda z: (z["genome"], z["read"]))
        read_rows.extend(boundary)

        # count and rho comparison by armset and margin
        for an in ("clean", "all"):
            arms = gd.arm_set(an)
            vw = gd.view(arms)
            sel_arms = set(arms)
            for mg in (0, 1, 2, 3, 9):
                rows = [r for r in matched if r["a"] in sel_arms and r["b"] in sel_arms
                        and r["margin"] >= mg]
                hic_rows = [r for r in rows if r["hic_in"]]
                pl_rows = [r for r in rows if r["pl_in"]]
                n_both = sum(1 for r in rows if r["hic_in"] and r["pl_in"])
                n_hic_only = sum(1 for r in rows if r["hic_in"] and not r["pl_in"])
                n_pl_only = sum(1 for r in rows if r["pl_in"] and not r["hic_in"])
                rho_h = matrix_rho(gd, vw, hic_rows, "hic_w", "hic_fin")
                rho_p = matrix_rho(gd, vw, pl_rows, "pl_w", "pl_fin")
                arm_key = "3" if an == "clean" else "0"
                ref = sref.get((g, arm_key, f"ex_margin{mg}"))
                compare_rows.append(dict(
                    genome=g, armset=an, margin=mg,
                    n_hic_in=len(hic_rows), n_places_in=len(pl_rows),
                    n_both=n_both, n_hic_only=n_hic_only, n_places_only=n_pl_only,
                    n_wt_hic=sum(r["hic_fin"] for r in hic_rows),
                    n_wt_places=sum(r["pl_fin"] for r in pl_rows),
                    rho_hic=L.fnum(rho_h), rho_places=L.fnum(rho_p),
                    delta_rho=L.fnum(rho_p - rho_h),
                    rho_round1_hic=sref.get((g, arm_key, f"ex_margin{mg}"), float("nan")),
                    diff_vs_round1=L.fnum(rho_h - sref.get((g, arm_key, f"ex_margin{mg}"), float("nan")))
                    if ref is not None else "nan"))

        # unfiltered HiC-Pro exact-window clean-arm verification (Lane C's convention)
        pfall = [r for r in pf if r.get("valid") and r["hic_in"]]
        for an in ("clean", "clean_no5q"):
            arms = gd.arm_set(an)
            vw = gd.view(arms)
            sel_arms = set(arms)
            rows = [r for r in pfall if r["a"] in sel_arms and r["b"] in sel_arms]
            rho_u = matrix_rho(gd, vw, rows, "hic_w", "hic_fin")
            # places base-filtered (read-level filtered) value from r2_03
            verify_rows.append(dict(genome=g, armset=an,
                                    access="hicpro_unfiltered_exact_all",
                                    n_pairs=len(rows),
                                    n_weight=sum(r["hic_fin"] for r in rows),
                                    rho=L.fnum(rho_u)))
    # attach places base-filtered values from r2_03 for the same armsets/stratum=all
    p03 = {}
    with open(f"{OUT}/r2_armset_sensitivity.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["window"] == "0-100kb" and r["stratum"] == "all" and r["stat"] in GEN2:
                p03[(r["stat"], r["armset"])] = r
    for r in verify_rows:
        pr = p03.get((r["genome"], r["armset"]))
        r["places_base_rho"] = pr["rho_weighted_full"] if pr else ""
        r["places_base_n"] = pr["n_contacts_pass"] if pr else ""

    def write(name, cols, rows):
        with open(f"{OUT}/{name}", "w") as f:
            f.write("\t".join(cols) + "\n")
            for r in rows:
                f.write("\t".join(str(r[c]) for c in cols) + "\n")

    write("r2_boundary_summary.tsv",
          ["genome", "pairs_flank_total", "valid_interchrom", "matched", "not_in_places",
           "invalid_or_same_chrom", "end_or_arm_mismatch", "mapq_mismatch",
           "hic_in_all", "hic_in_matched", "places_in_matched", "both_in",
           "hic_only", "places_only"], summary_rows)
    write("r2_boundary_convention_compare.tsv",
          ["genome", "armset", "margin", "n_hic_in", "n_places_in", "n_both",
           "n_hic_only", "n_places_only", "n_wt_hic", "n_wt_places",
           "rho_hic", "rho_places", "delta_rho", "rho_round1_hic", "diff_vs_round1"],
          compare_rows)
    write("r2_boundary_reconcile_reads.tsv",
          ["genome", "read", "arm_a", "arm_b", "clean_pair", "excluded_arm", "margin",
           "same_direction", "mapq_hic", "mapq_places", "edits_a", "edits_b",
           "hic_pos_a", "hic_pos_b", "edge_a", "edge_b", "hic_dist_a", "hic_dist_b",
           "places_dist_a", "places_dist_b", "delta_dist_a", "delta_dist_b",
           "hic_in", "places_in", "places_window", "similarity", "sim_class",
           "hic_weight", "places_weight", "category"], read_rows)
    write("r2_cleanarm_convention_verify.tsv",
          ["genome", "armset", "access", "n_pairs", "n_weight", "rho",
           "places_base_rho", "places_base_n"], verify_rows)
    print("wrote boundary summaries:", len(summary_rows), "compare rows:",
          len(compare_rows), "boundary reads:", len(read_rows))


if __name__ == "__main__":
    main()
