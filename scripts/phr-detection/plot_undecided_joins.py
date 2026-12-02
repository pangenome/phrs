#!/usr/bin/env python3
"""Figure of the 5 undecided telomere + N joins with wrong and correct controls.
Page 1: one panel per flank, 0-250 kb from the telomere: telomere repeats, TAR1, N run, the outer piece (telomere to N) and where it is
copied inside the flank (minimap2 asm20), ONT and HiFi depth per 1 kb, and the stretches that no read crosses with 5 kb on both sides.
Page 2: every checked join: ONT reads crossing the N run vs depth of the outer piece relative to a unique stretch.
A band under the pieces gives the KaryoScope chromosome assignment of each segment (HKS_human_CHM13_v2 labels: a CHM13 chromosome, or a
class such as autosome or submetacentric when the k-mers are shared by several chromosomes).
usage: plot_undecided_joins.py BINS.tsv PROFILE_ONT.tsv PROFILE_HIFI.tsv CHECK.tsv KS_COLORS.tsv OUT.pdf"""
import sys, collections
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
BINS, PONT, PHIFI, CHK, KSC, OUT = sys.argv[1:7]
kcol = {c[1]: c[2] for c in (l.rstrip("\n").split("\t") for l in open(KSC)) if c[0] == "chromosome"}
kchr = collections.defaultdict(list)
XMAX = 250
feat = collections.defaultdict(list)
for l in open(BINS):
    c = l.rstrip("\n").split("\t")
    if c[2] in ("TEL", "TAR1", "N"): feat[c[0]].append((c[2], int(c[3]) / 1000, int(c[4]) / 1000))
    elif c[2] == "chr": kchr[c[0]].append((c[5], int(c[3]) / 1000, int(c[4]) / 1000))
prof = collections.defaultdict(dict)
for f, pl in ((PONT, "ont"), (PHIFI, "hifi")):
    for l in open(f):
        c = l.rstrip("\n").split("\t")
        if c[0] != "flank": prof[(c[0], pl)][int(c[2])] = (float(c[3]), int(c[4]))
chk = {}
for l in open(CHK):
    c = l.rstrip("\n").split("\t")
    if c[0] == "flank": h = c; continue
    r = dict(zip(h, c)); chk[(r["flank"], r["platform"])] = r
G = {"A_undecided_flagged": ("undecided", "#d95f02"), "B_excluded_flagged": ("wrong join (excluded)", "#7570b3"), "D_correct_control": ("correct join", "#1b9e77")}
und = [f for (f, p), r in chk.items() if p == "ont" and r["group"].startswith("A_")]
pick = lambda g, names: [f for (f, p), r in chk.items() if p == "ont" and r["group"] == g and f.split(":")[0] in names]
ctrl = pick("B_excluded_flagged", {"HG00438#1#CM089167.1", "HG00733#1#CM099629.1"}) + pick("D_correct_control", {"NA18565#1#CM094318.1", "HG03516#2#CM089237.1"})
d95 = [f for (f, p), r in chk.items() if p == "ont" and r["group"] == "D_correct_control" and r["n_len"] != "NA" and int(r["n_len"]) > 10000]
ctrl += d95[:1]
rows = sorted(und, key=lambda f: float(chk[(f, "ont")]["n_start_kb"])) + ctrl
def short(f):
    return f.split("#")[0] + "#" + f.split("#")[1] + " " + f.rsplit("_", 2)[-2] + ("p" if f.endswith("parm") else "q")
with PdfPages(OUT) as pdf:
    fig, axs = plt.subplots(len(rows), 1, figsize=(11, 1.55 * len(rows) + 1.2), sharex=True)
    for ax, f in zip(axs, rows):
        r = chk[(f, "ont")]; lab, col = G[r["group"]]; n0 = float(r["n_start_kb"]); n1 = n0 + int(r["n_len"]) / 1000
        ymax = 1.0
        for pl, ls, c in (("ont", "-", "#252525"), ("hifi", "-", "#969696")):
            p = prof.get((f, pl), {})
            if not p: continue
            xs = sorted(k for k in p if k < XMAX); ys = [p[k][0] for k in xs]; ymax = max(ymax, max(ys) if ys else 1)
            ax.plot(xs, ys, ls, color=c, lw=1, label=f"{pl.upper()} depth")
        p = prof.get((f, "ont"), {})
        for k in sorted(p):  # bins no ONT read crosses with 5 kb on both sides
            if k < XMAX and p[k][1] == 0: ax.axvspan(k, k + 1, color="#fdd0a2", lw=0, zorder=0)
        top = ymax * 1.25
        ax.add_patch(plt.Rectangle((0, top * 0.86), n0, top * 0.07, color=col, alpha=0.6, lw=0))
        if r["copy_offset_kb"] != "NA":
            c0 = n1 + float(r["copy_offset_kb"]); c1 = c0 + n0 * float(r["copy_cover"])
            ax.add_patch(plt.Rectangle((c0, top * 0.86), c1 - c0, top * 0.07, facecolor="none", edgecolor=col, hatch="////", lw=1))
        for lab_, s, L in kchr[f]:  # KaryoScope chromosome band
            if s > XMAX: continue
            if lab_ not in kcol: sys.exit(f"FATAL no KaryoScope colour for {lab_}")
            ax.add_patch(plt.Rectangle((s, top * 0.74), min(L, XMAX - s), top * 0.08, color=kcol[lab_], lw=0))
            if lab_.startswith("chr") and L >= 12: ax.text(s + min(L, XMAX - s) / 2, top * 0.78, lab_[3:], ha="center", va="center", fontsize=6, color="white", fontweight="bold")
        for k, s, L in feat[f]:
            if s > XMAX: continue
            c = {"TEL": "black", "TAR1": "#e7298a", "N": "#636363"}[k]
            ax.add_patch(plt.Rectangle((s, top * 0.94), max(L, 0.6), top * 0.06, color=c, lw=0))
        ax.set_ylim(0, top); ax.set_xlim(0, XMAX)
        ax.set_ylabel("depth", fontsize=7); ax.tick_params(labelsize=7)
        crossing = r["spanning_reads"]; ratio = (float(r["outer_depth"]) / float(r["unique_depth"])) if r["unique_depth"] not in ("NA", "0.0") else float("nan")
        ax.set_title(f"{short(f)}  [{lab}]  N run {int(r['n_len']):,} bp at {n0:.1f} kb;  ONT reads crossing it: {crossing};  outer-piece depth / unique depth: {ratio:.2f};  copy identity {r['copy_identity']}",
                     fontsize=8, loc="left", color=col)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    axs[-1].set_xlabel("distance from the telomere (kb)")
    h = [plt.Line2D([], [], color="#252525", lw=1), plt.Line2D([], [], color="#969696", lw=1), plt.Rectangle((0, 0), 1, 1, color="#fdd0a2"),
         plt.Rectangle((0, 0), 1, 1, color="#999999", alpha=0.6), plt.Rectangle((0, 0), 1, 1, facecolor="none", edgecolor="#555555", hatch="////"),
         plt.Rectangle((0, 0), 1, 1, color="black"), plt.Rectangle((0, 0), 1, 1, color="#e7298a"), plt.Rectangle((0, 0), 1, 1, color="#636363"), plt.Rectangle((0, 0), 1, 1, color=kcol["autosome"])]
    fig.legend(h, ["ONT depth", "HiFi depth", "no ONT read crosses (5 kb each side)", "outer piece (telomere to N run)", "its copy inside the flank",
                   "telomere repeat", "TAR1", "N run", "KaryoScope: shared by several chromosomes\n(coloured = one chromosome, number in white)"], loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.97, bottom=0.09, hspace=0.55); pdf.savefig(fig); fig.savefig(OUT.replace(".pdf", ".p1.png"), dpi=130)
    fig, ax = plt.subplots(figsize=(7, 5))
    for g, (lab, col) in G.items():
        pts = [(int(r["spanning_reads"]), float(r["outer_depth"]) / float(r["unique_depth"]), f) for (f, p), r in chk.items()
               if p == "ont" and r["group"] == g and r["unique_depth"] not in ("NA", "0.0") and r["outer_depth"] != "NA" and r["spanning_reads"] != "NA"]
        ax.scatter([x for x, y, f in pts], [y for x, y, f in pts], s=40 if g.startswith("A_") else 25, color=col, label=f"{lab} ({len(pts)})", edgecolor="white", lw=0.5, zorder=3)
        if g.startswith("A_"):
            for x, y, f in pts: ax.annotate(short(f), (x, y), xytext=(6, 0), textcoords="offset points", fontsize=7, color=col, va="center")
    ax.set_xlabel("ONT reads crossing the N run (>= 5 kb on each side)"); ax.set_ylabel("depth of the outer piece / depth of a unique stretch")
    ax.axhline(1, color="#bdbdbd", lw=0.8, ls="--"); ax.legend(fontsize=8, frameon=False)
    ax.set_title("Telomere + N joins: reads across the join and depth of the piece outside it", fontsize=9, loc="left")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.tight_layout(); pdf.savefig(fig); fig.savefig(OUT.replace(".pdf", ".p2.png"), dpi=150)
print(f"{len(rows)} panels, wrote {OUT}")
