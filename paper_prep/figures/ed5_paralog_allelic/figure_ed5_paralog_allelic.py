#!/usr/bin/env python3
"""ED Fig 5 - scope of subtelomeric divergence: allelic vs paralogous vs community.

Run from this directory (paper version, 754-seed partition):
    ED5_K15=../../../data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv python3 figure_ed5_paralog_allelic.py


Reads the cohort run of scripts/ci/hprc_heterolog_divergence.py (JSON with per-class
histograms) plus the k=15 community assignments, and draws the panels:

  A  ECDF of substitution divergence by class, log x: allelic / paralog in-community /
     paralog out-of-community. Medians marked; fold-change vs allelic annotated.
  B  Fold-change of each class median against the allelic baseline (the "many X over
     allelic" statement), with the ancient-duplication reference band (100-1000x).
  C  Per-community cohesion: median intra-community divergence divided by the same arms'
     out-of-community divergence, ordered, with pair counts.
  D  For each chromosome end, sorted, the divergence of its closest partner on a different chromosome.

Usage:
  python3 scripts/ci/make_heterolog_figure.py --json /moosefs/erikg/phrs_tmp/hprc_het_hist.json \
      --out response/notes/heterolog_scope
"""
import argparse
import csv
import json
import math
import os
import statistics as st
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter
# Print size and text sizes of submission/scripts/figures/fig_style.py (1 pt here = 1 pt on the page, Nimbus Sans):
# axis titles 7 pt, ticks 6 pt, notes and legends 6 pt, the 44 end labels of panel d 5 pt.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../submission/scripts/figures"))
import fig_style as FS
FS.setup()
PLAIN = FuncFormatter(lambda v, _: f"{v:g}")  # log axes labelled 0.001, 1, 10, not 10^-3, 10^0, 10^1 (as Fig. 4)


def plain(axis):
    axis.set_major_formatter(PLAIN); axis.set_minor_formatter(NullFormatter())

K15 = os.environ.get("ED5_K15", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "../../../data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"))  # 754-seed partition
C_ALLELE = "#4c72b0"
C_IN = "#D95F02"
C_OUT = "#757575"


def hist_to_points(hist, bins_per_unit=10000):
    """[(d, weight)] from a weighted histogram whose bin i covers d = i/bins_per_unit."""
    return [(i / bins_per_unit, w) for i, w in enumerate(hist) if w]


def ecdf(points):
    tot = sum(w for _, w in points)
    xs, ys, run = [], [], 0.0
    for d, w in sorted(points):
        run += w
        xs.append(d)
        ys.append(run / tot)
    return xs, ys


def median_of(points):
    tot = sum(w for _, w in points)
    run = 0.0
    for d, w in sorted(points):
        run += w
        if run >= 0.5 * tot:
            return d
    return float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json",
                    default="/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/hprc_het.json",  # final set (the submission used /moosefs/erikg/phrs_tmp/hprc_het_final.json)
                    help="cohort run of scripts/ci/hprc_heterolog_divergence.py (see sources.tsv)")
    ap.add_argument("--out", default="figure_ed5_paralog_allelic")
    a = ap.parse_args()

    d = json.load(open(a.json))
    classes = d["summary"].get("classes", {})
    if not classes:
        sys.exit("no per-class histograms in this JSON - rerun the aggregator with hist dumping")
    pairs = [r for r in d["pairs"] if r["arm_a"] != r["arm_b"]]   # drop allelic self-pairs
    for r in pairs:
        for k in ("d_sub", "d_median_record", "frac_at_99.5pct", "aligned_bp"):
            try:
                r[k] = float(r[k])
            except (TypeError, ValueError):
                r[k] = float("nan")

    comm = {}
    with open(K15) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            comm[row["ChromArm"].strip()] = row["Community"].strip()

    alle = classes["allelic_between_indiv"]
    bpu = int(alle.get("hist_bins_per_unit", 10000))
    alle_pt = hist_to_points(alle["hist"], bpu) + hist_to_points(
        classes.get("allelic_within_indiv", alle)["hist"], bpu)
    intra_rows = [r for r in pairs if comm.get(r["arm_a"]) and comm.get(r["arm_a"]) == comm.get(r["arm_b"])]
    inter_rows = [r for r in pairs if comm.get(r["arm_a"]) and comm.get(r["arm_b"])
                  and comm[r["arm_a"]] != comm[r["arm_b"]]]
    # per-record medians are the fair comparison for pairs; rebuild a weighted point set
    # from each pair's per-record median weighted by its aligned bp (approximation, stated in caption)
    intra_pt = [(r["d_median_record"], r["aligned_bp"]) for r in intra_rows]
    inter_pt = [(r["d_median_record"], r["aligned_bp"]) for r in inter_rows]

    base = median_of(alle_pt) if alle_pt else 1e-3
    # Geometry in pt from the top-left (fig_style.Canvas), full text width: a and b frames of the same size,
    # c and d frames end at the right edge of b; d starts at the left edge of a.
    XL, F, XB = 40.0, 129.0, 205.0
    XR = XB + F
    Y1, H1, H2, H3 = 10.0, 62.0, 40.0, 32.0
    Y2 = Y1 + H1 + 54                           # c frame, under the a title and the three legend rows of a
    Y3 = Y2 + H2 + 32                           # d frame, under the c ticks and title
    CW, CH = 337.0, Y3 + H3 + 35                # 337 bp = 338.3 pt, within \textwidth (338.6 pt); 35 pt for the end labels and title
    cv = FS.Canvas(CW, CH); fig = cv.fig

    # ---- A: ECDF
    ax = cv.ax(XL, Y1, F, H1); cv.letter("a", 0, Y1 - 9)
    # record-level histograms only: exact, and consistent across curves
    inter_pt_rec = hist_to_points(classes["paralog_inter_chrom"]["hist"], bpu)
    intra_pt_rec = hist_to_points(classes["paralog_intra_chrom"]["hist"], bpu)
    for pt, lab, col in ((alle_pt, "allelic (same arm)", C_ALLELE),
                         (intra_pt_rec, "paralog, same chromosome", C_OUT),
                         (inter_pt_rec, "paralog, different chromosome", C_IN)):  # orange = different chromosome, as Fig. 4b
        xs, ys = ecdf(pt)
        ax.plot(xs, ys, color=col, lw=1.2, label=f"{lab}, median {median_of(pt)*100:.2f}%")
    ax.set_xscale("log")
    ax.set_xlim(1e-4, 0.2)
    plain(ax.xaxis)
    ax.set_xlabel("substitution divergence")
    ax.set_ylabel("cumulative fraction\nof aligned bp")
    ax.legend(loc="upper left", bbox_to_anchor=(-0.02, -24 / H1), frameon=False)  # below the panel (paper style), 24 pt under the frame (27 left the last row on the c labels)
    ax.axvline(base, color=C_ALLELE, ls=":", lw=0.8)
    ax.text(base * 0.92, 0.97, "allelic median\n%.2f%%" % (base * 100), color=C_ALLELE, ha="right", va="top", linespacing=1.0)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])  # the 0.2 steps of the earlier version, not the 0.25 steps of a 62 pt frame

    # ---- B: fold-change bars
    ax = cv.ax(XB, Y1, F, H1); cv.letter("b", XB - 30, Y1 - 9)
    labs = ["allelic", "paralog\nall\n(record)", "paralog\nin com-\nmunity\n(pair)", "paralog\nout of\ncom-\nmunity\n(pair)",
            "tightest\npair", "ancient\ndup\nfamilies"]   # 5 pt, hyphenated: six labels share 130 pt
    # record-level medians (exact) for allelic/all-paralog; pair-level medians for the
    # community split (labelled as such), which the aggregator does not accumulate per record
    vals = [1.0,
            median_of(inter_pt_rec) / base,
            median_of(intra_pt) / base,
            median_of(inter_pt) / base,
            min(r["d_sub"] for r in pairs if r["d_sub"] == r["d_sub"]) / base,
            100.0]
    cols = [C_ALLELE, C_IN, C_IN, C_IN, "#2a9d8f", "#cccccc"]  # orange = paralog on a different chromosome, as panel a
    bars = ax.bar(range(len(vals)), vals, color=cols, edgecolor="white")
    bars[-1].set_hatch("///")
    ax.set_yscale("log")
    plain(ax.yaxis)
    ax.set_xticks(range(len(vals)))
    ax.set_xticklabels(labs, linespacing=1.0, fontsize=FS.SMALL)
    ax.set_xlim(-0.6, 5.75)
    ax.set_ylabel("fold over\nallelic median", linespacing=1.0)  # two lines: one is longer than the 62 pt frame
    for i, v in enumerate(vals):
        ax.text(i if v < 100 else 5.65, v * 1.12, f"{v:.1f}x" if v < 100 else "100-1000x", ha="center" if v < 100 else "right")  # band label inside the frame
    ax.axhspan(100, 1000, color="#cccccc", alpha=0.35, zorder=0)
    ax.set_ylim(0.3, 2500)

    # ---- C: per-community cohesion
    XC = 74.0                                   # c frame left: room for its row labels
    ax = cv.ax(XC, Y2, XR - XC, H2); cv.letter("c", 0, Y2 - 9)  # panel D (divergence against the >= 99.5% fraction of the same records) removed 2026-12-11: its two axes are not independent
    rows = []
    for c in sorted(set(comm.values()), key=lambda z: int(z[1:])):
        memb = {x for x, v in comm.items() if v == c}
        ia = [r["d_sub"] for r in pairs if r["arm_a"] in memb and r["arm_b"] in memb]
        ob = [r["d_sub"] for r in pairs if (r["arm_a"] in memb) != (r["arm_b"] in memb)]
        if len(ia) >= 3 and len(ob) >= 10:
            rows.append((c, st.median(ia) / st.median(ob), len(ia), len(memb)))
    rows.sort(key=lambda r: r[1])
    ys = range(len(rows))
    ax.hlines(list(ys), 1.0, [r[1] for r in rows], color="#999999", lw=0.8)
    ax.plot([r[1] for r in rows], list(ys), "o", color=C_IN, ms=4)
    ax.axvline(1.0, color="k", lw=0.8)
    ax.set_yticks(list(ys))
    ax.set_yticklabels([f"{r[0]} ({r[3]} arms, {r[2]} pairs)" for r in rows])
    ax.set_xlabel("within-community divergence / out-of-community divergence")
    ax.set_xlim(0.3, 1.15)
    ax.set_ylim(-0.6, len(rows) - 0.4)          # the top dot (C7) clear of the frame
    ax.text(1.01, 1.5, "no\ncohesion", ha="left", va="center", color="#666666", linespacing=1.0)  # right of 1, between rows free of lines

    # ---- E: best non-homolog partner per end
    bestp = {}
    for r in pairs:
        if r["arm_a"].rsplit("_", 1)[0] == r["arm_b"].rsplit("_", 1)[0]:
            continue                      # inter-chromosomal partners only
        for e1, e2 in ((r["arm_a"], r["arm_b"]), (r["arm_b"], r["arm_a"])):
            if r["d_median_record"] != r["d_median_record"]:
                continue
            if e1 not in bestp or r["d_median_record"] < bestp[e1][0]:
                bestp[e1] = (r["d_median_record"], e2)
    short = lambda e: e.replace("chr", "").replace("_", "")
    ends = sorted(bestp, key=lambda e: bestp[e][0])
    vals = [bestp[e][0] for e in ends]
    print(f"panel E: {len(ends)} ends with an inter-chromosomal partner")
    axv = cv.ax(XL, Y3, XR - XL, H3); cv.letter("d", 0, Y3 - 12)  # 3 pt higher: the y title starts at the frame top
    axv.scatter(range(len(ends)), vals, s=8, color="#6a4c93", alpha=0.8, zorder=3, linewidths=0)
    axv.axhline(base, color=C_ALLELE, ls=":", lw=0.8, zorder=2)
    axv.axhline(st.median(vals), color=C_IN, lw=1.0, zorder=2)
    axv.set_yscale("log")
    plain(axv.yaxis)
    axv.set_xlim(-0.8, len(ends) - 0.2); axv.set_ylim(min(vals) * 0.7, max(vals) * 1.4)  # first and last dots clear of the frame
    axv.set_xticks(range(len(ends)))
    axv.set_xticklabels([f"{short(e)} ({short(bestp[e][1])})" for e in ends], rotation=90, fontsize=FS.SMALL)
    # y title longer than the 32 pt frame: top at the frame top (clear of the letter d), GAP pt left of the tick labels,
    # the excess runs down beside the end labels
    fig.canvas.draw(); rd = fig.canvas.get_renderer()
    x0 = min(t.get_window_extent(rd).x0 for t in axv.get_yticklabels() if t.get_text())
    fig.text((x0 - FS.GAP * fig.dpi / 72) / fig.bbox.width, 1 - Y3 / CH, "median divergence,\nclosest partner",
             rotation=90, ha="right", va="top", fontsize=FS.TITLE, linespacing=1.0)
    axv.set_xlabel("chromosome end (its closest partner on another chromosome)")
    axv.text(len(ends) - 0.6, base * 1.25, "allelic %.2f%%" % (base * 100), color=C_ALLELE, ha="right")  # right end: no dots near the lines there
    axv.text(0.2, st.median(vals) * 1.25, "median end %.2f%%" % (st.median(vals) * 100), color=C_IN)  # left end: dots stay below the line there
    # no panel titles (removed 2026-12-17): the caption describes each panel

    # no figure title (removed 2026-12-17, the caption names the figure); inputs logged instead
    print("input: %s window PAFs, %d arm pairs, %d communities" % (d["summary"]["n_files"], len(d["pairs"]), len(set(comm.values()))))
    cv.save(a.out)

    print("\nsummary for caption:")
    print(f"  allelic median       {base*100:.3f}%")
    print(f"  paralog (record, all) {median_of(inter_pt_rec)*100:.3f}% ({median_of(inter_pt_rec)/base:.1f}x)")
    print(f"  paralog in-community {median_of(intra_pt)*100:.3f}% "
          f"({median_of(intra_pt)/base:.1f}x)")
    print(f"  paralog out-community{median_of(inter_pt)*100:.3f}% "
          f"({median_of(inter_pt)/base:.1f}x)")
    print(f"  tightest pair        {min(r['d_sub'] for r in pairs if r['d_sub']==r['d_sub'])*100:.3f}%")
    print(f"  in-community tail    {st.mean([r['frac_at_99.5pct'] for r in intra_rows]):.3f}")
    print(f"  out-community tail   {st.mean([r['frac_at_99.5pct'] for r in inter_rows]):.3f}")


if __name__ == "__main__":
    main()
