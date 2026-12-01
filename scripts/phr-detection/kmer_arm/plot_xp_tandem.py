#!/usr/bin/env python3
"""Figure of the PAR1 61 bp minisatellite (DXYS20) in Xp flanks: per flank the array (1 kb bins), the smaller of the X and Y partner flank counts aligned per 5 kb
window (target PAF, >= 3 kb), the windows the paper caller failed, the paper PHR end and the mash PHR end. Page 1: the flanks where the
paper PHR ends within 50 kb; page 2: the same number of flanks where it continues, with the closest array lengths; page 3: per partner,
target-array kb covered vs the partner's own array length.
usage: plot_xp_tandem.py PREFIX OUT.pdf   (PREFIX = xp_tracks.py output prefix)"""
import sys, collections
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, LogNorm
PRE, OUT = sys.argv[1:3]
fl = {}
for l in open(PRE + ".flanks.tsv"):
    c = l.rstrip("\n").split("\t")
    if c[0] != "flank": fl[c[0]] = dict(a0=None if c[1] == "." else int(c[1]), a1=None if c[2] == "." else int(c[2]), al=int(c[3]), pl=int(c[4]), ml=int(c[5]))
bins = collections.defaultdict(dict); win = collections.defaultdict(dict)
for l in open(PRE + ".bins.tsv"):
    c = l.rstrip("\n").split("\t")
    if c[0] != "flank": bins[c[0]][int(c[1])] = float(c[2])
for l in open(PRE + ".windows.tsv"):
    c = l.rstrip("\n").split("\t")
    if c[0] != "flank": win[c[0]][int(c[1])] = (min(int(c[2]), int(c[3])), c[4])  # the paper needs >= 5 from each of 2 chromosomes: X and Y
stop = sorted([f for f in fl if fl[f]["pl"] <= 50000], key=lambda f: fl[f]["al"])
cont = [f for f in fl if fl[f]["pl"] > 50000]; used = set(); match = []
for f in stop:
    g = min((x for x in cont if x not in used), key=lambda x: abs(fl[x]["al"] - fl[f]["al"])); used.add(g); match.append(g)
match.sort(key=lambda f: fl[f]["al"])
arr_cm = LinearSegmentedColormap.from_list("arr", ["#ffffff", "#d95f02"]); cov_cm = LinearSegmentedColormap.from_list("cov", ["#f0f0f0", "#08519c"])
norm = LogNorm(1, 100)
def page(pdf, names, title):
    fig, ax = plt.subplots(figsize=(11, 0.42 * len(names) + 2.6))
    for r, f in enumerate(names):
        y = len(names) - 1 - r; d = fl[f]
        for b, v in bins[f].items():
            if v > 0.05: ax.add_patch(plt.Rectangle((b, y + 0.52), 1, 0.36, color=arr_cm(min(1, v / 0.6)), lw=0))
        for w, (n, p) in win[f].items():
            ax.add_patch(plt.Rectangle((w + 0.25, y + 0.08), 4.5, 0.36, color=cov_cm(norm(max(n, 1))) if n else "#ffffff", ec="#bdbdbd", lw=0.4))
            if p == "False": ax.plot(w + 2.5, y + 0.26, marker="x", color="#cb181d", ms=4, mew=1.2)
        ax.plot([d["pl"] / 1000] * 2, [y + 0.02, y + 0.94], color="black", lw=2)
        mx = min(d["ml"] / 1000, 150); ax.annotate("", xy=(mx, y + 0.97), xytext=(0, y + 0.97), arrowprops=dict(arrowstyle="->" if d["ml"] > 150000 else "-", color="#1b9e77", lw=1.5))
        ax.text(-2, y + 0.5, f"{f.split(':')[0]}  array {d['al']} kb", ha="right", va="center", fontsize=7)
    ax.set_xlim(0, 150); ax.set_ylim(-0.1, len(names) + 0.1); ax.set_yticks([]); ax.set_xlabel("distance from the Xp telomere (kb)")
    ax.set_title(title, fontsize=10, loc="left")
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    h = [plt.Rectangle((0, 0), 1, 1, color="#d95f02"), plt.Rectangle((0, 0), 1, 1, color="#08519c"), plt.Line2D([], [], marker="x", color="#cb181d", ls=""),
         plt.Line2D([], [], color="black", lw=2), plt.Line2D([], [], color="#1b9e77", lw=1.5)]
    ax.legend(h, ["61 bp array (1 kb bins, 12-mer period 61/122 bp)", "min(X, Y) partner flanks aligned >= 3 kb per 5 kb window (white = 0, dark = 100+)",
                  "window failed in the paper caller", "paper PHR end", "mash PHR (arrow = continues past 150 kb)"], fontsize=7, loc="upper center",
              bbox_to_anchor=(0.5, -0.06), ncol=2, frameon=False)
    fig.subplots_adjust(left=0.27, right=0.98, top=0.96, bottom=0.16); pdf.savefig(fig); return fig
with PdfPages(OUT) as pdf:
    f1 = page(pdf, stop, f"Xp flanks where the paper PHR ends within 50 kb ({len(stop)} of {len(fl)})"); f1.savefig(OUT.replace(".pdf", ".p1.png"), dpi=150)
    f2 = page(pdf, match, f"Xp flanks where the paper PHR continues, closest array lengths ({len(match)})"); f2.savefig(OUT.replace(".pdf", ".p2.png"), dpi=150)
    pts = [l.rstrip("\n").split("\t") for l in open(PRE + ".cover.tsv")][1:]
    pts = [(float(c[3]), float(c[4]), int(c[1])) for c in pts if c[3] != "NA"]
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    sc = ax.scatter([p[0] for p in pts], [p[1] for p in pts], c=[p[2] for p in pts], s=4, alpha=0.4, cmap="viridis", lw=0)
    ax.plot([0, 110], [0, 110], color="#636363", lw=1, ls="--"); fig.colorbar(sc, label="target array (kb)")
    ax.set_xlabel("partner's own array length (kb)"); ax.set_ylabel("target array covered by the partner's alignments (kb)")
    n = len(pts); k = sum(1 for p in pts if p[1] <= p[0] + 5)
    ax.set_title(f"{n} target-partner pairs: covered <= own array + 5 kb in {k} ({100 * k / n:.1f}%)", fontsize=9, loc="left")
    fig.tight_layout(); pdf.savefig(fig); fig.savefig(OUT.replace(".pdf", ".p3.png"), dpi=150)
print(f"stopped {len(stop)}, matched {len(match)}, pairs {n}, covered <= own + 5 kb {k}")
