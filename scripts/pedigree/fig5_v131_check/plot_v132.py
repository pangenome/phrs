#!/usr/bin/env python3
"""16:9 images of the v1.3.2 corrections of the WashU pedigree assemblies (same style as plot_patch1.py).

usage: plot_v132.py PACKAGE_DIR OUT_DIR
PACKAGE_DIR = release_v1.3.2: tables/qv.tsv (Merqury v1.3.1, v1.3.1-patch1, v1.3.2), changes/changes.tsv, original_contig_lengths.tsv.
out: OUT_DIR/2_quality.png (QV per haplotype, three versions), OUT_DIR/where_we_corrected_v1.3.2.png (changes per 1 Mb on the v1.3.1
coordinates, structural changes > 50 bp and reassembled regions marked); 13.33 x 7.5 in, 200 dpi. Changes inside a reassembled region
(no v1.3.1 position) are drawn as that region.
"""
import collections, csv, math, os, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.transforms as mtr
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap, LogNorm
R, O = sys.argv[1:3]; os.makedirs(O, exist_ok=True)
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#d9d8d4", "#fcfcfb"
BLUE, ORANGE, AQUA, GRAY, LBLUE = "#2a78d6", "#eb6834", "#1baf7a", "#a3a29e", "#9cc3ef"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": GRID, "figure.facecolor": SURF, "axes.facecolor": SURF})
W, H, DPI = 13.333, 7.5, 200
PEOPLE = [("PAN010", "grandmother"), ("PAN011", "grandfather"), ("PAN027", "mother"), ("PAN028", "granddaughter")]
def tsv(p): return list(csv.DictReader(open(p), delimiter="\t"))
def save(fig, name):
    fig.savefig(f"{O}/{name}", dpi=DPI, facecolor=SURF); plt.close(fig); print(f"wrote {O}/{name}", file=sys.stderr)
def title(fig, t, s):
    fig.text(0.04, 0.93, t, fontsize=24, weight="bold", color=INK); fig.text(0.04, 0.885, s, fontsize=14, color=INK2)
# 2 quality
q = {(r["sample"], r["haplotype"], r["version"]): (float(r["QV"]), int(r["error_kmers"])) for r in tsv(f"{R}/tables/qv.tsv")}
haps = [(sm, h) for sm, _ in PEOPLE for h in ("1", "2")]
fig = plt.figure(figsize=(W, H)); title(fig, "Base accuracy goes up in all 8 haplotypes (v1.3.2)", "merqury QV from Illumina 21-mers (k-mers in the assembly but not in the reads), +1 QV = 21% fewer errors")
ax = fig.add_axes([0.22, 0.14, 0.36, 0.66]); tr = mtr.blended_transform_factory(ax.transAxes, ax.transData)
for i, (sm, h) in enumerate(haps):
    y = len(haps) - 1 - i; (a_, ka), (p_, kp), (b_, kb) = (q[(sm, h, v)] for v in ("v1.3.1", "v1.3.1-patch1", "v1.3.2"))
    ax.plot([min(a_, p_, b_), max(a_, p_, b_)], [y, y], color=GRID, lw=3, solid_capstyle="round", zorder=1)
    ax.scatter([a_], [y], s=70, fc="white", ec=GRAY, lw=2, zorder=2); ax.scatter([p_], [y], s=70, color=LBLUE, ec="white", lw=1.5, zorder=3)
    ax.scatter([b_], [y], s=80, color=BLUE, ec="white", lw=1.5, zorder=4)
    ax.text(1.03, y, f"{a_:.2f} → {p_:.2f} → {b_:.2f}   {ka:,} → {kb:,} ({100 * (kb - ka) / ka:+.1f}%)", transform=tr, va="center", ha="left", fontsize=11, color=INK2)
ax.text(1.03, len(haps) - 0.4, "QV v1.3.1 → patch1 → v1.3.2   error k-mers v1.3.1 → v1.3.2", transform=tr, ha="left", fontsize=10.5, color=INK2)
ax.set_yticks(range(len(haps))); ax.set_yticklabels([f"{sm} ({dict(PEOPLE)[sm]}) h{h}" for sm, h in haps][::-1], fontsize=11)
ax.tick_params(axis="y", length=0); ax.set_xlim(56.5, 61.2); ax.set_xlabel("QV"); ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
fig.legend(handles=[plt.scatter([], [], s=70, fc="white", ec=GRAY, lw=2, label="v1.3.1 release"), plt.scatter([], [], s=70, color=LBLUE, label="v1.3.1-patch1"),
                    plt.scatter([], [], s=80, color=BLUE, label="v1.3.2")], loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.0), frameon=False, fontsize=12)
save(fig, "2_quality.png")
# where
lens = collections.defaultdict(dict)
for r in tsv(f"{R}/original_contig_lengths.tsv"):
    if r["version"] == "v131": lens[(r["sample"], r["haplotype"])][r["contig"].split("#")[-1]] = int(r["length"])
dens = collections.Counter(); struct, reasm = [], []; n_small = n_struct = n_all = n_nopos = 0
for r in tsv(f"{R}/changes/changes.tsv"):
    if r["status"] != "applied": continue
    n_all += 1
    sm, h = r["haplotype"].split("#"); c = r["contig"].split("#")[-1]
    if r["source"] == "reassembly": reasm.append((sm, h, c, int(r["v131_start"]), int(r["v131_end"]))); continue
    if r["v131_start"] == ".": n_nopos += 1; continue
    p = int(r["v131_start"])
    if r["class"] == "structural": struct.append((sm, h, c, p)); n_struct += 1
    else: dens[(sm, h, c, p // 1_000_000)] += 1; n_small += 1
CHR = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
cm = LinearSegmentedColormap.from_list("b", ["#e3eefb", BLUE, "#0d3b73"]); nm = LogNorm(1, max(dens.values()))
fig = plt.figure(figsize=(W, H))
title(fig, "Where we changed the sequence (v1.3.2)", f"{n_all:,} changes on the v1.3.1 coordinates: {n_small:,} small (shade = changes per 1 Mb), {n_struct} > 50 bp, {len(reasm)} reassembled regions")
for k, (sm, nmn) in enumerate(PEOPLE):
    ax = fig.add_axes([0.04 + k * 0.24, 0.13, 0.21, 0.64]); ax.set_title(f"{sm} ({nmn})", fontsize=14, weight="bold", loc="left")
    chrs = [c for c in CHR if c in lens[(sm, "1")] or c in lens[(sm, "2")]]
    for i, c in enumerate(chrs):
        for h in ("1", "2"):
            L = lens[(sm, h)].get(c)
            if L is None: continue
            y = len(chrs) - 1 - i + (0.17 if h == "1" else -0.17)
            ax.add_patch(Rectangle((0, y - 0.12), L / 1e6, 0.24, fc="#eceae6", ec="none"))
            for b in range(math.ceil(L / 1e6)):
                n = dens.get((sm, h, c, b))
                if n: ax.add_patch(Rectangle((b, y - 0.12), 1, 0.24, fc=cm(nm(n)), ec="none", zorder=2))
    for s_, h, c, p in struct:
        if s_ != sm: continue
        y = len(chrs) - 1 - chrs.index(c) + (0.17 if h == "1" else -0.17); ax.add_patch(Rectangle((p / 1e6 - 0.4, y - 0.17), 0.8, 0.34, fc=ORANGE, ec="none", zorder=3))
    for s_, h, c, a, b in reasm:
        if s_ != sm: continue
        y = len(chrs) - 1 - chrs.index(c) + (0.17 if h == "1" else -0.17); ax.add_patch(Rectangle((a / 1e6 - 0.75, y - 0.2), max((b - a) / 1e6, 1.5), 0.4, fc=AQUA, ec="none", zorder=4))
    ax.set_ylim(-0.7, len(chrs) - 0.3); ax.set_xlim(0, 260); ax.set_yticks(range(len(chrs))); ax.set_yticklabels([c[3:] for c in chrs][::-1], fontsize=9.5)
    ax.tick_params(axis="x", labelsize=10)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    ax.tick_params(axis="y", length=0)
hs = [Rectangle((0, 0), 1, 1, color=BLUE, label="small changes (darker = more per Mb)"), Rectangle((0, 0), 1, 1, color=ORANGE, label="change > 50 bp"),
      Rectangle((0, 0), 1, 1, color=AQUA, label="reassembled region"), Rectangle((0, 0), 1, 1, color="#eceae6", label="chromosome (upper bar h1, lower h2)")]
fig.legend(handles=hs, loc="upper left", ncol=4, frameon=False, fontsize=11, bbox_to_anchor=(0.035, 0.87))
fig.text(0.04, 0.015, f"x axis: position on v1.3.1 (Mb). {n_nopos} changes made inside a reassembled region or inside bases inserted by an earlier change have no v1.3.1 position and are not drawn.", fontsize=10.5, color=INK2)
cax = fig.add_axes([0.80, 0.062, 0.15, 0.012]); tk = [t for t in (1, 10, 100, 1000) if t <= nm.vmax]
cb = fig.colorbar(plt.cm.ScalarMappable(norm=nm, cmap=cm), cax=cax, orientation="horizontal", ticks=tk); cb.ax.set_xticklabels([str(t) for t in tk])
cb.ax.minorticks_off(); cb.ax.tick_params(labelsize=9); fig.text(0.79, 0.068, "small changes per Mb", ha="right", va="center", fontsize=10, color=INK2)
save(fig, "where_we_corrected_v1.3.2.png")
