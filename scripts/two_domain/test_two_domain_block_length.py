#!/usr/bin/env python3
"""Test the block-length polarity of the two-domain subtelomeric model.

Model (Flint et al. 1997; Mefford & Trask 2002), the part NOT covered by the
existing per-window test in report 04:

  distal domain   (near telomere) = SHORT blocks, shared with MANY ends
  proximal domain (centromere-ward) = LONGER blocks, shared with FEW ends

Three questions, one test each
------------------------------
Q1 polarity   : is block length anti-correlated with sharing breadth?
                -> Spearman(block_len, n_arms), overall, per arm, and inside
                   distance strata (the stratum control removes the distance
                   confound that couples both variables to position).
Q2 gradient   : does sharing breadth fall with distance from the telomere?
                -> Spearman(dist, n_arms) and Spearman(dist, block_len).
Q3 contrast   : distal vs proximal block length and breadth, with a rank-sum
                test and Cliff's delta.

Input is the ``.nodes.tsv`` / ``.blocks.tsv`` pair from graph_block_sharing.py.
Output is a report on stdout plus figure-ready tables under --out-prefix.

    python3 scripts/two_domain/test_two_domain_block_length.py \
        --blocks /moosefs/.../two_domain_block.blocks.tsv \
        --nodes  /moosefs/.../two_domain_block.nodes.tsv \
        --out-prefix /moosefs/.../plots/two_domain_block_length
"""

from __future__ import annotations

import argparse
import json
import sys

import numpy as np
import pandas as pd
from scipy import stats


def spearman(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 5 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0:
        return np.nan, np.nan, int(ok.sum())
    rho, p = stats.spearmanr(x[ok], y[ok])
    return float(rho), float(p), int(ok.sum())


def cliffs_delta(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if len(a) == 0 or len(b) == 0:
        return np.nan
    # delta = P(a>b) - P(a<b), computed via the rank-sum statistic (no O(n*m) loop)
    u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
    return float(2.0 * u / (len(a) * len(b)) - 1.0)


def line(txt=""):
    print(txt)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blocks", help="blocks.tsv from graph_block_sharing.py")
    ap.add_argument("--nodes", help="nodes.tsv from graph_block_sharing.py")
    ap.add_argument("--out-prefix", help="prefix for output tables")
    ap.add_argument("--distal-max-kb", type=float, default=150.0,
                    help="distal group = dist_kb < this (default 150)")
    ap.add_argument("--min-arms", type=int, default=1,
                    help="keep only blocks/nodes reaching at least this many arms")
    ap.add_argument("--n-strata", type=int, default=5, help="distance strata for the control")
    args = ap.parse_args()
    if not args.blocks and not args.nodes:
        sys.exit("need --blocks and/or --nodes")

    summary = {}
    blk = nd = None
    if args.blocks:
        blk = pd.read_csv(args.blocks, sep="\t")
        blk = blk[blk["n_arms"] >= args.min_arms].copy()
        line("blocks: %d rows, %d paths, %d arms" % (len(blk), blk["path"].nunique(), blk["arm"].nunique()))
    if args.nodes:
        nd = pd.read_csv(args.nodes, sep="\t")
        nd = nd[nd["n_arms"] >= args.min_arms].copy()
        line("nodes : %d rows, %d arms max breadth" % (len(nd), nd["n_arms"].max()))

    if blk is not None and len(blk):
        line()
        line("=== Q1  polarity: block_len vs n_arms (distal short+broad, proximal long+narrow) ===")
        rho, p, n = spearman(blk["block_len_kb"], blk["n_arms"])
        line("  overall          rho = %+.3f  p = %.2g  n = %d" % (rho, p, n))
        summary["q1_overall"] = {"rho": rho, "p": p, "n": n}
        rho2, p2, n2 = spearman(blk["block_len_kb"], blk["n_arms"] / blk["flank_n_arms"].clip(lower=1))
        line("  control: breadth as a fraction of the flank's own arm set")
        line("                   rho = %+.3f  p = %.2g  n = %d" % (rho2, p2, n2))
        summary["q1_flank_normalised"] = {"rho": rho2, "p": p2, "n": n2}

        line()
        line("  per-arm rho(len, n_arms)  (arms with >= 50 blocks):")
        per_arm = []
        for arm, g in blk.groupby("arm"):
            r, pp, nn = spearman(g["block_len_kb"], g["n_arms"])
            per_arm.append({"arm": arm, "n_blocks": len(g), "rho": r,
                            "p": pp,
                            "median_len_kb": float(g["block_len_kb"].median()),
                            "median_n_arms": float(g["n_arms"].median()),
                            "median_dist_kb": float(g["dist_kb"].median())})
        pa = pd.DataFrame(per_arm).sort_values("rho")
        big = pa[pa["n_blocks"] >= 50]
        if len(big):
            neg = int((big["rho"] < 0).sum())
            line("    %d/%d arms negative (%.0f%%), median rho = %+.3f" % (
                neg, len(big), 100.0 * neg / len(big), float(big["rho"].median())))
            summary["q1_per_arm"] = {"n_arms_tested": int(len(big)), "n_negative": neg,
                                     "median_rho": float(big["rho"].median())}
            line("    most negative: " + ", ".join(
                "%s %+.2f" % (r.arm, r.rho) for r in big.head(5).itertuples()))
            line("    most positive: " + ", ".join(
                "%s %+.2f" % (r.arm, r.rho) for r in big.tail(5).itertuples()))

        line()
        line("  distance-stratum control (Spearman inside each dist_kb stratum):")
        strata = []
        edges = np.linspace(blk["dist_kb"].min(), blk["dist_kb"].max(), args.n_strata + 1)
        for lo, hi in zip(edges[:-1], edges[1:]):
            g = blk[(blk["dist_kb"] >= lo) & (blk["dist_kb"] < hi)]
            r, pp, nn = spearman(g["block_len_kb"], g["n_arms"])
            strata.append({"dist_lo_kb": lo, "dist_hi_kb": hi, "n_blocks": len(g),
                           "rho_len_arms": r, "p": pp,
                           "median_len_kb": float(g["block_len_kb"].median()) if len(g) else np.nan,
                           "median_n_arms": float(g["n_arms"].median()) if len(g) else np.nan})
        st = pd.DataFrame(strata)
        print(st.to_string(index=False, float_format=lambda v: "%+.3f" % v))

        line()
        line("=== Q2  gradient: sharing falls with distance from the telomere ===")
        for x, lab in [("n_arms", "n_arms"), ("block_len_kb", "block_len_kb"),
                       ("flank_n_arms", "flank_n_arms")]:
            if x in blk:
                r, p, n = spearman(blk["dist_kb"], blk[x])
                line("  rho(dist_kb, %-13s) = %+.3f  p = %.2g  n = %d" % (lab, r, p, n))
                summary["q2_" + lab] = {"rho": r, "p": p, "n": n}

        line()
        line("=== Q3  distal (<%g kb) vs proximal blocks ===" % args.distal_max_kb)
        d = blk[blk["dist_kb"] < args.distal_max_kb]
        pr = blk[blk["dist_kb"] >= args.distal_max_kb]
        for lab, col in [("block_len_kb", "block_len_kb"), ("n_arms", "n_arms")]:
            mw_p = stats.mannwhitneyu(d[col], pr[col], alternative="two-sided").pvalue if len(d) and len(pr) else np.nan
            line("  %-13s distal median %11.1f (n=%d) | proximal median %11.1f (n=%d) | "
                 "Cliff d = %+.3f | rank-sum p = %.2g" % (
                     lab, d[col].median(), len(d), pr[col].median(), len(pr),
                     cliffs_delta(d[col], pr[col]), mw_p))
            summary["q3_" + lab] = {"distal_median": float(d[col].median()),
                                    "proximal_median": float(pr[col].median()),
                                    "cliffs_delta": cliffs_delta(d[col], pr[col]),
                                    "p": float(mw_p)}

        line()
        line("  binned by distance from telomere (figure-ready):")
        bins = list(range(0, 501, 25))
        blk["dist_bin_kb"] = pd.cut(blk["dist_kb"], bins=bins, right=False)
        binned = (blk.groupby("dist_bin_kb", observed=True)
                  .agg(n_blocks=("block_len_kb", "size"),
                       median_len_kb=("block_len_kb", "median"),
                       median_n_arms=("n_arms", "median"),
                       median_n_chroms=("n_chroms", "median"),
                       mean_n_arms_raw=("n_arms", lambda s: s.mean()))
                  .reset_index())
        binned["dist_bin_kb"] = binned["dist_bin_kb"].astype(str)
        print(binned.to_string(index=False, float_format=lambda v: "%.1f" % v))

    if nd is not None and len(nd):
        line()
        line("=== Q1b polarity at NODE resolution (independent of the run definition) ===")
        r, p, n = spearman(nd["node_len"], nd["n_arms"])
        line("  rho(node_len, n_arms) = %+.3f  p = %.2g  n = %d" % (r, p, n))
        summary["q1b_node_len_vs_arms"] = {"rho": r, "p": p, "n": n}
        edges = np.linspace(nd["mean_dist_kb"].min(), nd["mean_dist_kb"].max(), args.n_strata + 1)
        rows = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            g = nd[(nd["mean_dist_kb"] >= lo) & (nd["mean_dist_kb"] < hi)]
            rr, pp, nn = spearman(g["node_len"], g["n_arms"])
            rows.append({"dist_lo_kb": lo, "dist_hi_kb": hi, "n_nodes": len(g),
                         "rho_node_len_arms": rr, "p": pp})
        print(pd.DataFrame(rows).to_string(index=False, float_format=lambda v: "%+.3f" % v))

    if args.out_prefix:
        if blk is not None and len(blk):
            binned.to_csv(args.out_prefix + ".binned.tsv", sep="\t", index=False)
            pa.to_csv(args.out_prefix + ".perarm.tsv", sep="\t", index=False)
            st.to_csv(args.out_prefix + ".strata.tsv", sep="\t", index=False)
        with open(args.out_prefix + ".summary.json", "w") as fh:
            json.dump(summary, fh, indent=2)
        line()
        line("wrote %s.{binned,perarm,strata}.tsv and .summary.json" % args.out_prefix)


if __name__ == "__main__":
    main()
