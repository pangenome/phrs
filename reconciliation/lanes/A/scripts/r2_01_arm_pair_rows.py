#!/usr/bin/env python3
"""Lane A round 2 step 1: eligible arm-pair rows for the six genomes in the three
distance windows 0-100, 100-600 and 600-1000 kb (places convention, 5-Mb clean arms).

Outputs:
  tables/r2_armpair_rows.tsv       one row per genome x window x clean inter-chromosomal arm pair
                                   (3010 rows per window), with counts by direction, MAPQ and
                                   margin, exposures, weighted matrix value and zero flags
  tables/r2_arm_exposure.tsv       arm-level exposures (end count, placed read ends per window)
                                   and 5-Mb exclusion / partial-overlap membership
  tables/r2_overhang_by_end.tsv    50-kb bin overhang of the published-bin set around each
                                   exact 100-kb flank window (PHR side and far side)
  tables/r2_overhang_summary.tsv   per-genome summary of the overhang lengths
"""
import collections, csv, gzip, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUT = os.path.join(LANE, "tables")
sys.path.insert(0, HERE)
import r2_lib as L

COLS = [
    "genome", "window", "arm_a", "arm_b", "chrom_a", "chrom_b", "arm_type",
    "similarity", "sim_class",
    "n_ends_a", "n_ends_b", "end_pair_exposure", "placed_ends_a", "placed_ends_b",
    "n_contacts", "n_weight_finite", "matrix_contact",
    "n_same_dir", "n_opp_dir",
    "n_mapq0", "n_mapq1", "n_mapq2plus",
    "n_margin0", "n_margin1", "n_margin2", "n_margin3_8", "n_margin9",
    "n_m1", "n_m2", "n_m3", "n_m9",
    "n_m3_mapq0", "n_m3_mapq1", "n_m3_mapq2plus",
    "n_m3_same_dir", "n_m3_opp_dir",
    "n_m3_mapq1plus_same_dir", "n_m3_mapq1plus_opp_dir",
    "n_m3_mapq0_same_dir", "n_m3_mapq0_opp_dir",
    "n_m3_mapq2plus_same_dir", "n_m3_mapq2plus_opp_dir",
    "zero_all", "zero_m3",
]


def bc(src_idx, mask, n, weights=None):
    x = src_idx[mask]
    if weights is None:
        return np.bincount(x, minlength=n).astype(int)
    return np.bincount(x, weights=weights[mask], minlength=n)


def rows_for_genome(g):
    gd = L.GenomeData(g)
    arms = gd.arms
    clean = gd.clean
    vw = gd.view(clean)
    n = vw["n_pairs"]
    idx = vw["idx"]
    local = vw["local"]
    out = []
    for wn in L.WINDOWS:
        arr = gd.contact[wn]
        if len(arr):
            m_arm = local[arr["k"]] >= 0
            loc = local[arr["k"][m_arm]]
            dr = arr["dir"][m_arm]
            mq = arr["mq"][m_arm]
            mg = arr["mg"][m_arm]
            fin = arr["fin"][m_arm]
            w = arr["w"][m_arm]
        else:
            loc = np.array([], int); dr = np.array([], int); mq = np.array([], int)
            mg = np.array([], int); fin = np.array([], bool); w = np.array([], float)
        n_contacts = bc(loc, np.ones(len(loc), bool), n)
        n_fin = bc(loc, fin, n)
        wsum = bc(loc, fin, n, weights=w)
        matrix_contact = wsum / vw["div"]
        n_same = bc(loc, dr == 1, n); n_opp = bc(loc, dr == 0, n)
        n_q0 = bc(loc, mq == 0, n); n_q1 = bc(loc, mq == 1, n); n_q2 = bc(loc, mq >= 2, n)
        n_m0 = bc(loc, mg == 0, n); n_m1b = bc(loc, mg == 1, n); n_m2b = bc(loc, mg == 2, n)
        n_m38 = bc(loc, (mg >= 3) & (mg <= 8), n); n_m9b = bc(loc, mg == 9, n)
        n_m1 = bc(loc, mg >= 1, n); n_m2 = bc(loc, mg >= 2, n)
        n_m3 = bc(loc, mg >= 3, n); n_m9 = bc(loc, mg >= 9, n)
        m3 = mg >= 3
        n_m3_q0 = bc(loc, m3 & (mq == 0), n)
        n_m3_q1 = bc(loc, m3 & (mq == 1), n)
        n_m3_q2 = bc(loc, m3 & (mq >= 2), n)
        n_m3_same = bc(loc, m3 & (dr == 1), n)
        n_m3_opp = bc(loc, m3 & (dr == 0), n)
        n_m3_q1p_same = bc(loc, m3 & (mq >= 1) & (dr == 1), n)
        n_m3_q1p_opp = bc(loc, m3 & (mq >= 1) & (dr == 0), n)
        n_m3_q0_same = bc(loc, m3 & (mq == 0) & (dr == 1), n)
        n_m3_q0_opp = bc(loc, m3 & (mq == 0) & (dr == 0), n)
        n_m3_q2p_same = bc(loc, m3 & (mq >= 2) & (dr == 1), n)
        n_m3_q2p_opp = bc(loc, m3 & (mq >= 2) & (dr == 0), n)
        pe = gd.placed_ends[wn]
        for k in range(n):
            pi, pj = gd.pairs[idx[k]]
            a, b = arms[pi], arms[pj]
            ta, tb = a[-1], b[-1]
            out.append(dict(
                genome=g, window=wn, arm_a=a, arm_b=b,
                chrom_a=L.CH(a), chrom_b=L.CH(b),
                arm_type="".join(sorted((ta, tb))),
                similarity=L.fnum(vw["sim"][k]), sim_class=vw["cls"][k],
                n_ends_a=gd.nh[a], n_ends_b=gd.nh[b],
                end_pair_exposure=gd.nh[a] * gd.nh[b],
                placed_ends_a=pe.get(a, 0), placed_ends_b=pe.get(b, 0),
                n_contacts=int(n_contacts[k]), n_weight_finite=int(n_fin[k]),
                matrix_contact=L.fnum(matrix_contact[k]),
                n_same_dir=int(n_same[k]), n_opp_dir=int(n_opp[k]),
                n_mapq0=int(n_q0[k]), n_mapq1=int(n_q1[k]), n_mapq2plus=int(n_q2[k]),
                n_margin0=int(n_m0[k]), n_margin1=int(n_m1b[k]), n_margin2=int(n_m2b[k]),
                n_margin3_8=int(n_m38[k]), n_margin9=int(n_m9b[k]),
                n_m1=int(n_m1[k]), n_m2=int(n_m2[k]), n_m3=int(n_m3[k]), n_m9=int(n_m9[k]),
                n_m3_mapq0=int(n_m3_q0[k]), n_m3_mapq1=int(n_m3_q1[k]),
                n_m3_mapq2plus=int(n_m3_q2[k]),
                n_m3_same_dir=int(n_m3_same[k]), n_m3_opp_dir=int(n_m3_opp[k]),
                n_m3_mapq1plus_same_dir=int(n_m3_q1p_same[k]),
                n_m3_mapq1plus_opp_dir=int(n_m3_q1p_opp[k]),
                n_m3_mapq0_same_dir=int(n_m3_q0_same[k]),
                n_m3_mapq0_opp_dir=int(n_m3_q0_opp[k]),
                n_m3_mapq2plus_same_dir=int(n_m3_q2p_same[k]),
                n_m3_mapq2plus_opp_dir=int(n_m3_q2p_opp[k]),
                zero_all=int(n_contacts[k] == 0), zero_m3=int(n_m3[k] == 0),
            ))
    return gd, out


def overhang_rows(gd):
    rows = []
    for e in gd.ends:
        x = gd.fl[e]
        lo, hi = x["lo"], x["hi"]; c = x["c"]; q = x["q"]
        bins = [b for b in range((lo // 50000) * 50000,
                                 ((hi - 1) // 50000 + 1) * 50000, 50000)
                if (c, b) in gd.Wt]
        if not bins:
            continue
        first, last_end = min(bins), max(bins) + 50000
        if q:   # PHR is to the right of the exact flank window
            phr_ov = last_end - hi
            far_ov = lo - first
        else:   # PHR is to the left
            phr_ov = lo - first
            far_ov = last_end - hi
        rows.append(dict(genome=gd.g, end=e, arm=x["arm"], chrom=c, arm_orient=("q" if q else "p"),
                         edge=x["e"], edge_mod_50k=x["e"] % 50000,
                         phr_side_overhang_bp=int(phr_ov), far_side_overhang_bp=int(far_ov),
                         n_bins_covering=len(bins), flank_len_bp=int(hi - lo)))
    return rows


def write(path, cols, rows):
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")


def main():
    all_rows = []
    exp_rows = []
    ov_rows = []
    ov_sum = []
    for g in L.GEN:
        gd, rows = rows_for_genome(g)
        all_rows.extend(rows)
        for a in gd.arms:
            exp_rows.append(dict(
                genome=g, arm=a, excluded_100pct=int(a in gd.excluded),
                clean=int(a not in gd.excluded), cov_pct=L.COV_PCT[g].get(a, ""),
                partial_overlap=int(a in gd.partial), n_ends=gd.nh[a],
                placed_ends_0_100kb=gd.placed_ends["0-100kb"].get(a, 0),
                placed_ends_100_600kb=gd.placed_ends["100-600kb"].get(a, 0),
                placed_ends_600_1000kb=gd.placed_ends["600-1000kb"].get(a, 0)))
        ov = overhang_rows(gd)
        ov_rows.extend(ov)
        phr = [r["phr_side_overhang_bp"] for r in ov]
        far = [r["far_side_overhang_bp"] for r in ov]
        ov_sum.append(dict(genome=g, n_ends=len(ov),
                           phr_overhang_min=min(phr), phr_overhang_median=float(np.median(phr)),
                           phr_overhang_max=max(phr), n_phr_overhang_zero=sum(v == 0 for v in phr),
                           far_overhang_min=min(far), far_overhang_median=float(np.median(far)),
                           far_overhang_max=max(far), n_far_overhang_zero=sum(v == 0 for v in far)))
        print(g, "rows", len(rows), "clean arms", len(gd.clean),
              "overhang phr median", np.median(phr), "range", min(phr), max(phr), flush=True)
    write(f"{OUT}/r2_armpair_rows.tsv", COLS, all_rows)
    write(f"{OUT}/r2_arm_exposure.tsv",
          ["genome", "arm", "excluded_100pct", "clean", "cov_pct", "partial_overlap",
           "n_ends", "placed_ends_0_100kb", "placed_ends_100_600kb", "placed_ends_600_1000kb"],
          exp_rows)
    write(f"{OUT}/r2_overhang_by_end.tsv",
          ["genome", "end", "arm", "chrom", "arm_orient", "edge", "edge_mod_50k",
           "phr_side_overhang_bp", "far_side_overhang_bp", "n_bins_covering", "flank_len_bp"],
          ov_rows)
    write(f"{OUT}/r2_overhang_summary.tsv",
          ["genome", "n_ends", "phr_overhang_min", "phr_overhang_median", "phr_overhang_max",
           "n_phr_overhang_zero", "far_overhang_min", "far_overhang_median",
           "far_overhang_max", "n_far_overhang_zero"], ov_sum)
    print("wrote", len(all_rows), "arm-pair rows;", len(exp_rows), "arm exposure rows;",
          len(ov_rows), "overhang rows")


if __name__ == "__main__":
    main()
