#!/usr/bin/env python3
"""16:9 zoom image of the largest v1.3.1-patch1 corrections (same style as plot_corrections.py).

usage: plot_zoom.py FIGDATA_DIR OUT_PNG   (FIGDATA_DIR = zoom_figdata.py output)
Per case: released window (upper bar) and patch1 window (lower bar) on the same kb scale, aligned blocks of the consensus chain as gray
bands, released bases removed in red, patch1 bases added in blue; Merqury error k-mers as ticks above (released) and below (patch1).
"""
import collections, csv, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
F, OUT = sys.argv[1:3]
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#d9d8d4", "#fcfcfb"; BLUE, RED, GRAY, LIGHT = "#2a78d6", "#c41e3a", "#a3a29e", "#eceae6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.edgecolor": GRID, "figure.facecolor": SURF, "axes.facecolor": SURF})
ROLE = {"PAN010": "grandmother", "PAN011": "grandfather", "PAN027": "mother", "PAN028": "granddaughter"}
def tsv(p): return list(csv.DictReader(open(f"{F}/{p}"), delimiter="\t"))
cases = tsv("zoom_cases.tsv"); bl = collections.defaultdict(list); km = collections.defaultdict(list)
for r in tsv("zoom_blocks.tsv"): bl[r["case"]].append(tuple(int(r[k]) for k in ("rel_start", "rel_end", "fin_start", "fin_end")))
for r in tsv("zoom_kmers.tsv"): km[(r["case"], r["assembly"])].append(int(r["pos"]))
fig = plt.figure(figsize=(13.333, 7.5))
fig.text(0.04, 0.93, f"The {len(cases)} largest corrections, before and after", fontsize=24, weight="bold")
fig.text(0.04, 0.84, "Upper bar v1.3.1 release, lower bar v1.3.1-patch1, same kb scale. Gray bands join the same sequence, red = released bases removed,\nblue = bases added. Ticks above and below = merqury error k-mers (assembly 21-mers absent from the person's Illumina reads).", fontsize=12, color=INK2, linespacing=1.4)
for i, c in enumerate(cases):
    k = c["case"]; ws, we, fs, fe = (int(c[x]) for x in ("win_start", "win_end", "fin_win_start", "fin_win_end")); W = max(we - ws, fe - fs) / 1000
    ax = fig.add_axes([0.04 + (i % 3) * 0.325, 0.50 - (i // 3) * 0.40, 0.27, 0.18]); ax.set_xlim(0, W); ax.set_ylim(-0.25, 1.35); ax.axis("off")
    ax.add_patch(Rectangle((0, 0.85), (we - ws) / 1000, 0.15, fc=RED, ec="none")); ax.add_patch(Rectangle((0, 0.0), (fe - fs) / 1000, 0.15, fc=BLUE, ec="none"))
    for t0, t1, q0, q1 in bl[k]:
        a, b = (max(t0, ws) - ws) / 1000, (min(t1, we) - ws) / 1000; x, y = (max(q0, fs) - fs) / 1000, (min(q1, fe) - fs) / 1000
        ax.add_patch(Rectangle((a, 0.85), b - a, 0.15, fc=LIGHT, ec="none")); ax.add_patch(Rectangle((x, 0.0), y - x, 0.15, fc=LIGHT, ec="none"))
        ax.add_patch(Polygon([(a, 0.85), (b, 0.85), (y, 0.15), (x, 0.15)], fc=GRID, ec="none", alpha=0.6))
    for p in km[(k, "released")]: ax.plot([(p - ws) / 1000] * 2, [1.03, 1.13], color=INK2, lw=0.5)
    for p in km[(k, "patch1")]: ax.plot([(p - fs) / 1000] * 2, [-0.13, -0.03], color=INK2, lw=0.5)
    ax.text(0, 1.45, f"{c['sample']} ({ROLE[c['sample']]}) h{c['haplotype']}\n{c['contig'].split('#')[-1]}:{int(c['orig_start']):,}   {int(c['orig_bp']) / 1000:,.1f} kb -> {int(c['final_bp']) / 1000:,.1f} kb", fontsize=11, weight="bold", va="bottom", linespacing=1.3)
    ax.text(0, -0.3, f"{int(c['substitutions']):,} substitutions, {int(c['small_indels']):,} indels < 50 bp, {c['large_indels']} >= 50 bp\n"
            f"error k-mers within 1 kb {int(c['merqury_kmers_orig']):,} -> {int(c['merqury_kmers_final']):,}\n"
            f"reads closer to release/patch: HiFi {c['hifi_votes_old_new']}, ONT {c['ont_votes_old_new']}\nwindow {W:.0f} kb",
            fontsize=9, color=INK2, va="top", linespacing=1.35)
fig.savefig(OUT, dpi=200, facecolor=SURF); print(f"wrote {OUT}", file=sys.stderr)
