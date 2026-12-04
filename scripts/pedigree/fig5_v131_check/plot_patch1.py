#!/usr/bin/env python3
"""16:9 images that explain the v1.3.1-patch1 corrections of the WashU pedigree assemblies (same style as plot_corrections.py).

usage: plot_patch1.py PACKAGE_DIR OUT_DIR
PACKAGE_DIR = release_v1.3.1-patch1: tables/v131p1.<SM>.{changes,summary,reverts}.tsv, original_contig_lengths.tsv,
g1_manual_fixes_minimal.tsv next to this script.
out: OUT_DIR/1_method.png, 2_quality.png (13.33 x 7.5 in, 200 dpi)
"""
import collections, csv, os, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
R, O = sys.argv[1:3]; os.makedirs(O, exist_ok=True)
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#d9d8d4", "#fcfcfb"
BLUE, ORANGE, AQUA, GRAY = "#2a78d6", "#eb6834", "#1baf7a", "#a3a29e"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": GRID, "figure.facecolor": SURF, "axes.facecolor": SURF})
W, H, DPI = 13.333, 7.5, 200
PEOPLE = [("PAN010", "grandmother"), ("PAN011", "grandfather"), ("PAN027", "mother"), ("PAN028", "granddaughter")]
def hapname(sm, h):
    return f"{sm} ({dict(PEOPLE)[sm]}) h{h}"
def tsv(p): return list(csv.DictReader(open(p), delimiter="\t"))
summ = [r for sm, _ in PEOPLE for r in tsv(f"{R}/tables/v131p1.{sm}.summary.tsv")]
chg = [r for sm, _ in PEOPLE for r in tsv(f"{R}/tables/v131p1.{sm}.changes.tsv")]
rev = [r for sm, _ in PEOPLE for r in tsv(f"{R}/tables/v131p1.{sm}.reverts.tsv")]
fx = {(r["version"], r["sample"], r["step"]): r for r in tsv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "g1_manual_fixes_minimal.tsv"))}
lens = collections.defaultdict(dict)
for r in tsv(f"{R}/original_contig_lengths.tsv"): lens[(r["version"], r["sample"], int(r["haplotype"]))][r["contig"].split("#")[-1]] = int(r["length"])
def save(fig, name):
    fig.savefig(f"{O}/{name}", dpi=DPI, facecolor=SURF); plt.close(fig); print(f"wrote {O}/{name}", file=sys.stderr)
def title(fig, t, s):
    fig.text(0.04, 0.93, t, fontsize=24, weight="bold", color=INK); fig.text(0.04, 0.885, s, fontsize=14, color=INK2)
# 1 method
fig = plt.figure(figsize=(W, H)); title(fig, "How we corrected the four v1.3.1 assemblies (v1.3.1-patch1)", "One script for all four people; each change is checked with the person's own reads, then against the relatives")
g1 = sum(r["step"] == "G1" for r in chg); er = [r for r in chg if r["step"] == "end_replace"][0]
steps = [("1  Find suspect regions", "HiFi depth and mismatches\nin 10 kb bins", f"{486 + 385 + 214 + 486:,} regions"),
         ("2  Reassemble locally", "own HiFi and ONT reads within\n400 kb of each region,\nhifiasm (HiFi, ONT, both)", ""),
         ("3  Let the reads vote", "replace only when both HiFi\nand ONT reads fit the new\npiece better", ""),
         ("4  Change only the error", "align piece to release (WFA2);\nkeep only the differences\nin the flagged window", ""),
         ("5  Polish and check", "HiFi polishing; drop pieces that\nadd merqury error k-mers, also\nafter polishing", f"{g1} pieces kept"),
         ("6  Fix two ends", f"PAN011 h2 chr9q: last {int(er['orig_bp']):,} bp\nfrom a PAN011-only contig;\nPAN027 h1 chr22q: tail trimmed", "2 end fixes"),
         ("7  Ask the relatives", "per difference: relatives carry\nonly the released allele and\nerror k-mers rise -> put back", f"{len(rev) + 1} differences put back"),
         ("8  Corrected assemblies", "v1.3.1-patch1: no change raises\nmerqury error k-mers", f"{len(chg)} changes")]
ax = fig.add_axes([0.03, 0.03, 0.94, 0.80]); ax.set_xlim(0, 4); ax.set_ylim(0, 2); ax.axis("off")
for i, (t, d, n) in enumerate(steps):
    r, cidx = divmod(i, 4); x, y0 = cidx + 0.06, 1.06 - r * 1.02; c = ORANGE if i == 5 else AQUA if i == 6 else BLUE
    ax.add_patch(FancyBboxPatch((x, y0), 0.86, 0.86, boxstyle="round,pad=0.0,rounding_size=0.03", fc="white", ec=c, lw=2))
    ax.add_patch(Rectangle((x, y0 + 0.72), 0.86, 0.14, fc=c, ec=c))
    ax.text(x + 0.43, y0 + 0.79, t, ha="center", va="center", fontsize=13, color="white", weight="bold")
    ax.text(x + 0.43, y0 + 0.47, d, ha="center", va="center", fontsize=11.5, color=INK, linespacing=1.4)
    if n: ax.text(x + 0.43, y0 + 0.12, n, ha="center", va="center", fontsize=13, color=INK, weight="bold")
    if cidx < 3: ax.annotate("", xy=(x + 0.93, y0 + 0.43), xytext=(x + 0.87, y0 + 0.43), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1.8))
ax.annotate("", xy=(0.5, 0.915), xytext=(3.5, 1.05), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1.8))
save(fig, "1_method.png")
# 2 quality
import matplotlib.transforms as mtr
fig = plt.figure(figsize=(W, H)); title(fig, "Base accuracy goes up in all 8 haplotypes (v1.3.1-patch1)", "merqury QV from Illumina 21-mers (k-mers in the assembly but not in the reads); +1 QV = 21% fewer errors")
ax = fig.add_axes([0.25, 0.14, 0.42, 0.66]); tr = mtr.blended_transform_factory(ax.transAxes, ax.transData)
for i, r in enumerate(summ):
    y = len(summ) - 1 - i; a_, b_ = float(r["QV_orig"]), float(r["QV_final"])
    ax.plot([a_, b_], [y, y], color=GRID, lw=3, solid_capstyle="round", zorder=1)
    ax.scatter([a_], [y], s=70, fc="white", ec=GRAY, lw=2, zorder=2); ax.scatter([b_], [y], s=80, color=BLUE, ec="white", lw=1.5, zorder=3)
    ko, kf = int(r["merqury_kmers_orig"]), int(r["merqury_kmers_final"])
    ax.text(1.03, y, f"{a_:.2f} → {b_:.2f}   {ko:,} → {kf:,} ({100 * (kf - ko) / ko:+.1f}%)", transform=tr, va="center", ha="left", fontsize=11, color=INK2)
ax.text(1.03, len(summ) - 0.4, "QV                     error k-mers", transform=tr, ha="left", fontsize=10.5, color=INK2)
ax.set_yticks(range(len(summ))); ax.set_yticklabels([hapname(r["sample"], int(r["haplotype"])) for r in summ][::-1], fontsize=11)
ax.tick_params(axis="y", length=0); ax.set_xlim(56.5, 61.2); ax.set_xlabel("QV"); ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
fig.legend(handles=[plt.scatter([], [], s=70, fc="white", ec=GRAY, lw=2, label="v1.3.1 release"), plt.scatter([], [], s=80, color=BLUE, label="v1.3.1-patch1")],
           loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), frameon=False, fontsize=12)
save(fig, "2_quality.png")
