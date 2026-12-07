#!/usr/bin/env python3
"""Release image per version: where the errors were and of what kind, with QV before and after (genome_wide_<lab>.png).
Same style as plot_corrections.py.

usage: plot_release.py RESULTS_DIR OUT_DIR [LENS_VERSION:LABEL:PREFIX:TABLES_DIR]
RESULTS_DIR = results/corrected_release: <lab>/<v>.<SM>.summary.tsv, corrections/corrections.tsv (error_nature.py .nature.tsv), original_contig_lengths.tsv.
default v1.1 and v1.3.1 (v11:v1.1:v11:v1.1 and v131:v1.3.1:v131:v1.3.1); one 4-field argument plots one version, for example
v131:v1.3.1-patch1:v131p1:tables (summary tables TABLES_DIR/PREFIX.<SM>.summary.tsv, contig lengths of LENS_VERSION).
out: OUT_DIR/genome_wide_<LABEL>.png (13.33 x 7.5 in, 200 dpi); log on stderr.
"""
import collections, csv, os, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
R, O = sys.argv[1:3]; os.makedirs(O, exist_ok=True)
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#d9d8d4", "#fcfcfb"
BLUE, ORANGE, AQUA, GRAY, RED, PURPLE = "#2a78d6", "#eb6834", "#1baf7a", "#a3a29e", "#c41e3a", "#7a5cc4"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": GRID, "figure.facecolor": SURF, "axes.facecolor": SURF})
W, H, DPI = 13.333, 7.5, 200
PEOPLE = [("PAN010", "grandmother"), ("PAN011", "grandfather"), ("PAN027", "mother"), ("PAN028", "granddaughter")]
VERS = [tuple(sys.argv[3].split(":"))] if len(sys.argv) > 3 else [("v11", "v1.1", "v11", "v1.1"), ("v131", "v1.3.1", "v131", "v1.3.1")]
CLS = [("structural", RED, "insertion or deletion >= 50 bp"), ("small_indel", BLUE, "indels < 50 bp"), ("substitution", PURPLE, "substitutions only"),
       ("gap", AQUA, "gap closed"), ("end_replace", ORANGE, "chromosome-end fix"), ("identical", GRAY, "no base difference")]
COL = {c: k for c, k, _ in CLS}; COL["tip_trim"] = ORANGE
def log(m): print(m, file=sys.stderr, flush=True)
def hapname(sm, h):
    return f"{sm} ({dict(PEOPLE)[sm]}) h{h}"
def tsv(p): return list(csv.DictReader(open(p), delimiter="\t"))
def save(fig, name):
    fig.savefig(f"{O}/{name}", dpi=DPI, facecolor=SURF); plt.close(fig); log(f"wrote {O}/{name}")
def title(fig, t, s):
    fig.text(0.5, 0.935, t, fontsize=24, weight="bold", color=INK, ha="center"); fig.text(0.5, 0.89, s, fontsize=13, color=INK2, ha="center")
lens = collections.defaultdict(dict)
for r in tsv(f"{R}/original_contig_lengths.tsv"): lens[(r["version"], r["sample"], int(r["haplotype"]))][r["contig"]] = int(r["length"])
CHR = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
def legend(fig, n, y):  # one entry per class present, with its count (tip_trim counted with the end fixes)
    hs = [Rectangle((0, 0), 1, 1, color=k, label=f"{lab} ({n[c] + (n['tip_trim'] if c == 'end_replace' else 0)})") for c, k, lab in CLS if n[c] or (c == "end_replace" and n["tip_trim"])]
    fig.legend(handles=hs, loc="upper center", ncol=len(hs), frameon=False, fontsize=12, bbox_to_anchor=(0.5, y), handlelength=1.2, columnspacing=2.0)
for v, lab, pre, td in VERS:
    chg = tsv(f"{R}/corrections/corrections.tsv"); summ = {(r["sample"], int(r["haplotype"])): r for sm, _ in PEOPLE for r in tsv(f"{R}/{td}/{pre}.{sm}.summary.tsv")}
    n = collections.Counter(r["class"] for r in chg); log(f"{lab}: {len(chg)} changes, classes {dict(n)}")
    # genome wide
    fig = plt.figure(figsize=(W, H))
    title(fig, f"The {len(chg)} corrections of {lab}", "positions on v1.3.1, haplotype 1 upper bar, haplotype 2 lower bar; QV = Merqury, v1.3.1 → patch1")
    for k, (sm, nm) in enumerate(PEOPLE):
        ax = fig.add_axes([0.055 + k * 0.237, 0.075, 0.205, 0.60]); nc = sum(r["sample"] == sm for r in chg)
        ax.text(0.5, 1.115, f"{sm} ({nm})", transform=ax.transAxes, fontsize=14, weight="bold", ha="center", va="bottom")
        q = f"{nc} corrections\nQV " + ",  ".join(f"h{h} {float(summ[(sm, h)]['QV_orig']):.2f} → {float(summ[(sm, h)]['QV_final']):.2f}" for h in (1, 2))
        ax.text(0.5, 1.015, q, transform=ax.transAxes, ha="center", va="bottom", fontsize=9.5, color=INK2, linespacing=1.4)
        chrs = [c for c in CHR if f"{sm}#1#{c}" in lens[(v, sm, 1)] or f"{sm}#2#{c}" in lens[(v, sm, 2)]]
        for i, c in enumerate(chrs):
            for h in (1, 2):
                L = lens[(v, sm, h)].get(f"{sm}#{h}#{c}")
                if L is not None: ax.add_patch(Rectangle((0, len(chrs) - 1 - i + (0.17 if h == 1 else -0.17) - 0.12), L / 1e6, 0.24, fc="#eceae6", ec="none"))
        for r in sorted((r for r in chg if r["sample"] == sm), key=lambda r: r["class"] in ("end_replace", "tip_trim", "gap", "structural")):
            c = r["contig"].split("#")[-1]; i = chrs.index(c); h = int(r["haplotype"]); y = len(chrs) - 1 - i + (0.17 if h == 1 else -0.17)
            a, b = int(r["orig_start"]) / 1e6, int(r["orig_end"]) / 1e6
            ax.add_patch(Rectangle((min(a, lens[(v, sm, h)][r["contig"]] / 1e6 - 1.5), y - 0.17), max(b - a, 1.5), 0.34, fc=COL[r["class"]], ec="none", zorder=3))
        ax.set_ylim(-0.7, len(chrs) - 0.3); ax.set_xlim(0, 260); ax.set_yticks(range(len(chrs))); ax.set_yticklabels([c[3:] for c in chrs][::-1], fontsize=9.5)
        ax.set_xlabel("position (Mb)", fontsize=11); ax.tick_params(axis="x", labelsize=10); ax.tick_params(axis="y", length=0)
        for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    legend(fig, n, 0.87)
    save(fig, f"genome_wide_{lab}.png")
