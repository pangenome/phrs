#!/usr/bin/env python3
"""One 16:9 image per chromosome-end fix and assembly version: contigs, synteny, KaryoScope (chromosome, telomere, TAR1), read support.

usage: plot_end_fixes.py FIGDATA_DIR OUT_DIR
FIGDATA_DIR = endfix_figdata_<version> (endfix_figdata_v.sbatch): coords.tsv, seqs.fa, reads_released.tsv, reads_remap.tsv, chr22q_tip_read_ends.tsv,
chr22q_bins.tsv; synteny_windows.tsv (synteny_windows.py on seqs.fa); ks/out/seqs.HKS_human_CHM13_v2.<feature_set>.smoothed.bed and ks/colors.tsv
(karyoscope_flanks.sbatch on seqs.fa, gemini).
out: OUT_DIR/5a_end_fix_PAN011_chr9q_<version>.png, OUT_DIR/5b_end_fix_PAN027_chr22q_<version>.png (13.33 x 7.5 in, 200 dpi); log on stderr.
Read depth: primary and supplementary records (no secondary) in 2 kb bins; MAPQ 0 = the read aligns equally well somewhere else.
"""
import collections, csv, os, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch, Polygon
from matplotlib.lines import Line2D
F, O = sys.argv[1:3]
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#d9d8d4", "#fcfcfb"
BLUE, ORANGE, GRAY, RED, LIGHT = "#2a78d6", "#eb6834", "#a3a29e", "#c41e3a", "#eceae6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": GRID, "figure.facecolor": SURF, "axes.facecolor": SURF})
W, H, DPI = 13.333, 7.5, 200
def log(m): print(m, file=sys.stderr, flush=True)
def tsv(p): return list(csv.DictReader(open(p), delimiter="\t"))
C = {k: (v if k == "version" else int(v)) for k, v in tsv(f"{F}/coords.tsv")[0].items()}
VL = {"v11": "v1.1", "v131": "v1.3.1"}[C["version"]]; log(f"{F}: {C}")
R9, J9R, C9, J9C, R22, CUT = C["L9R"], C["J9R"], C["L9C"], C["J9C"], C["L22R"], C["CUT22"]
def title(fig, t, s):
    fig.text(0.04, 0.935, t, fontsize=21, weight="bold", color=INK); fig.text(0.04, 0.893, s, fontsize=12.5, color=INK2)
def clean(ax, left=True):
    for sp in ("top", "right") + (() if left else ("left",)): ax.spines[sp].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
col = {(r["feature_set"], r["feature"]): r["color"] for r in tsv(f"{F}/ks/colors.tsv")}
KSB = {}
for fs in ("chromosome", "subtelomeric"):
    for l in open(f"{F}/ks/out/seqs.HKS_human_CHM13_v2.{fs}.smoothed.bed"):
        t = l.rstrip("\n").split("\t"); KSB.setdefault((t[0], fs), []).append((int(t[1]), int(t[2]), t[3]))
SUB = ("canonical_telomere", "noncanonical_telomere", "telomere_like", "ITS", "TAR1")
GEN = {"autosome", "metacentric", "submetacentric", "acrocentric", "categorized", "sex"}
def ks_rows(ax, rows, x0, x1, leg_c, leg_s):  # rows: (label, name, length, rev[, shift kb]); x = (pos - length) / 1000 + shift, or -pos / 1000 for a p end (rev)
    for i, (lab, nm, Ln, rev, *sh) in enumerate(rows):
        sh = sh[0] if sh else 0; y = len(rows) - 1 - i
        for fs, y0, h, leg in (("chromosome", y - 0.05, 0.45, leg_c), ("subtelomeric", y - 0.38, 0.28, leg_s)):
            if (nm, fs) not in KSB: sys.exit(f"ERROR no KaryoScope {fs} for {nm}")
            for a, b, ft in KSB[(nm, fs)]:
                if (fs == "subtelomeric" and ft not in SUB) or ft == "novel": continue  # novel = k-mers not in the CHM13 database, left blank
                c = col.get((fs, ft))
                if c is None: sys.exit(f"ERROR no KaryoScope color for {fs} {ft}")
                xa, xb = (-b / 1000, -a / 1000) if rev else ((a - Ln) / 1000 + sh, (b - Ln) / 1000 + sh)
                if xb < x0 or xa > x1: continue
                ax.add_patch(Rectangle((xa, y0), xb - xa, h, fc=c, ec="none")); leg.setdefault(ft, [c, 0])[1] += min(xb, x1) - max(xa, x0)
    ax.set_ylim(-0.6, len(rows) - 0.4); ax.set_xlim(x0, x1); ax.tick_params(axis="y", length=0); clean(ax, False); ax.grid(False)
def ks_handles(leg_c, leg_s, minkb):
    h = [Patch(color=v[0], label=f.replace("_telomere", " telomere").replace("_", " ")) for f, v in leg_s.items()]
    h += [Patch(color=v[0], label=f"KS {f}") for f, v in sorted(leg_c.items(), key=lambda x: int(x[0][3:]) if x[0][3:].isdigit() else 99) if v[1] >= minkb and f not in GEN]
    log(f"KaryoScope chromosome labels < {minkb} kb, drawn but not in the legend: {sorted(f for f, v in leg_c.items() if v[1] < minkb and f not in GEN)}")
    return h + [Patch(color=col[("chromosome", "categorized")], label="KS several chromosomes")]
def depth(rows, contig, end, lo, bin_, mq):
    n = collections.Counter()
    for r in rows:
        if r["contig"] != contig or int(r["flag"]) & 256 or int(r["mapq"]) < mq: continue
        a, b = int(r["ref_start"]), int(r["ref_end"])
        for k in range(max(a, end - lo) // bin_, (min(b, end) - 1) // bin_ + 1):
            s, e = k * bin_, (k + 1) * bin_; n[k] += max(0, min(b, e) - max(a, s)) / bin_
    ks_ = range((end - lo) // bin_, end // bin_ + 1)
    return [((k * bin_ + bin_ / 2 - end) / 1000) for k in ks_], [n[k] for k in ks_]
rel = tsv(f"{F}/reads_released.tsv"); rem = tsv(f"{F}/reads_remap.tsv"); sy = tsv(f"{F}/synteny_windows.tsv")
os.makedirs(O, exist_ok=True)
# ---------- 9q
X0, X1 = -175, 1.5
b1 = {int(r["q_from_tip_start"]) // 1000: int(r["differences"]) for r in sy if r["pair"] == "rel_vs_chr1p"}  # key = far edge of the bin, kb
k = 4  # the chr1p copy: 1 kb bins identical to chr1p from the tip (the first 3 kb are telomere repeats, allowed to differ) up to the first bin that differs
while b1.get(k, 1) == 0: k += 1
SW = -k; log(f"9q: released = chr1p in 1 kb bins from 3 kb to {k - 1} kb from the tip; bin {k - 1}-{k} kb has {b1.get(k)} differences; chr1p copy = last {k} kb")
bc = [r for r in sy if r["pair"] == "rel_vs_cor"]
d_far = sum(int(r["differences"]) for r in bc if int(r["q_from_tip_end"]) >= k * 1000)
d_near = sum(int(r["differences"]) for r in bc if int(r["q_from_tip_end"]) < k * 1000)
log(f"9q released vs corrected: {d_far} differences farther than {k} kb from the tip, {d_near} in the last {k} kb")
fig = plt.figure(figsize=(W, H))
title(fig, f"PAN011 (grandfather) h2, chr9q end: released vs corrected ({VL})",
      f"Released: the last {k} kb are a copy of the PAN011 h1 chr1p end. Corrected: same as the chr9q of PAN027 (mother)")
gs = fig.add_gridspec(3, 2, left=0.17, right=0.985, top=0.85, bottom=0.08, height_ratios=[3.0, 1.0, 1.0], width_ratios=[5.2, 1.0], hspace=0.3, wspace=0.05)
DCOL = [(0, 0, "#1f4e9c", "identical"), (1, 9, "#8fb3e3", "1-9 differences"), (10, 10**9, "#e6e4df", ">= 10 differences")]
TR = [("PAN011 h1 chr1p\n(released, p end)", "rel_PAN011_h1_chr1p", 0, True), ("PAN011 h2 chr9q\nreleased", "rel_PAN011_h2_chr9q", 300000, False),
      ("PAN011 h2 chr9q\ncorrected", "cor_PAN011_h2_chr9q", 300000, False), ("PAN027 (mother) h2 chr9q\n(inherited from PAN011)", "PAN027_h2_chr9q", 300000, False)]
YT = [3, 2, 1, 0]; BH = 0.16
a0 = fig.add_subplot(gs[0, 0]); a0.set_xlim(X0, X1); a0.set_ylim(-0.5, 3.5)
for y in YT: a0.add_patch(Rectangle((X0, y - BH), -X0, 2 * BH, fc=LIGHT, ec=INK2, lw=0.5))
for y in (3, 2): a0.add_patch(Rectangle((SW, y - BH), -SW, 2 * BH, fc=RED, ec="none", alpha=0.9))
a0.add_patch(Rectangle((-(C9 - J9C) / 1000, 1 - BH), (C9 - J9C) / 1000, 2 * BH, fc="none", ec=BLUE, lw=1.6))
a0.add_patch(Rectangle((-(R9 - J9R) / 1000, 2 - BH), (R9 - J9R) / 1000, 2 * BH, fc="none", ec=INK, lw=1.2, ls="--"))
a0.text(SW / 2, 3, f"source: first {k} kb of chr1p", color="white", fontsize=8.5, ha="center", va="center", weight="bold")
a0.text(SW / 2, 2, f"wrong: copy of chr1p ({k} kb)", color="white", fontsize=8.5, ha="center", va="center", weight="bold")
a0.text(-(R9 - J9R) / 1000 + 1, 2, f"replaced {(R9 - J9R) / 1000:.1f} kb (dashed); up to -{k} kb the new sequence\nis the same as before ({d_far} differences)", color=INK, fontsize=7.5, va="center")
a0.text(-(C9 - J9C) / 1000 + 1, 1, f"new sequence ({(C9 - J9C) / 1000:.1f} kb, local assembly of PAN011 reads)", color=BLUE, fontsize=8, va="center")
r1 = [r for r in sy if r["pair"] == "rel_vs_chr1p"]
dn = sum(int(r["differences"]) for r in r1 if int(r["q_from_tip_start"]) < k * 1000 and int(r["q_from_tip_end"]) >= 3000)  # bins 3 kb .. k-1 kb
df = [(int(r["differences"]), int(r["aligned_bp"])) for r in r1 if int(r["q_from_tip_end"]) >= k * 1000 and int(r["q_from_tip_start"]) <= 152000]
log(f"9q released vs chr1p: {dn} differences from 3 to {k - 1} kb; {sum(d for d, _ in df)} differences in {sum(a for _, a in df)} aligned bp from {k} to 152 kb")
a0.text(-110, 2.5, f"shared subtelomeric duplication, not identical:\n{sum(d for d, _ in df)} differences in {sum(a for _, a in df) / 1000:.0f} kb", fontsize=8, ha="center", va="center", color=INK,
        bbox=dict(fc=SURF, ec="none", alpha=0.85, pad=1.5))
a0.text(SW / 2, 2.5, f"identical: {dn} differences in {k - 4} kb\n(last 3 kb: telomere repeat count differs)", fontsize=8, ha="center", va="center", color="white", weight="bold")
FX = {"rel_vs_chr1p": (2, 3, lambda t: -t / 1000), "rel_vs_cor": (2, 1, lambda t: (t - 300000) / 1000), "cor_vs_mother": (1, 0, lambda t: (t - 300000) / 1000)}
for r in sy:
    yq, yt, fx = FX[r["pair"]]; d = int(r["differences"]); c = next(b[2] for b in DCOL if b[0] <= d <= b[1])
    qa, qb = -int(r["q_from_tip_start"]) / 1000, -int(r["q_from_tip_end"]) / 1000
    ta, tb = sorted((fx(int(r["t_start"])), fx(int(r["t_end"]))))
    if qb < X0 or tb < X0: continue
    sq, st_ = (BH, -BH) if yt > yq else (-BH, BH)
    a0.add_patch(Polygon([(qa, yq + sq), (qb, yq + sq), (tb, yt + st_), (ta, yt + st_)], fc=c, ec=c, lw=0.3, zorder=0))
a0.set_yticks(YT); a0.set_yticklabels([t[0] for t in TR], fontsize=9.5); a0.tick_params(axis="y", length=0)
for sp in ("top", "right", "left"): a0.spines[sp].set_visible(False)
a0.set_xlabel("distance to the chromosome end (kb)", fontsize=9.5, labelpad=2)
a0.legend(handles=[Patch(color=b[2], label=b[3]) for b in DCOL], title="synteny links, 1 kb bins", title_fontsize=8.5, frameon=False, fontsize=8.5,
          loc="upper left", bbox_to_anchor=(0.0, 1.13), ncol=3)
leg_c, leg_s = {}, {}
az = fig.add_subplot(gs[0, 1]); ks_rows(az, TR, -12, 0.3, leg_c, leg_s); az.set_ylim(-0.5, 3.5); az.set_yticks([])
az.set_xlabel("last 12 kb", fontsize=9.5, labelpad=2); az.set_title("KaryoScope (KS): chromosome\n(top), telomere/TAR1 (bottom)", fontsize=8.5, color=INK2, loc="left")
hl = None
for i, (tech, nm) in enumerate((("hifi", "HiFi"), ("ont", "ONT"))):
    a = fig.add_subplot(gs[1 + i, 0])
    for rows, end, c, lab in ((rel, R9, GRAY, "released"), (rem, C9, BLUE, "corrected")):
        sub = [r for r in rows if r["label"] == (f"{tech}_PAN011" if rows is rel else f"{tech}_PAN011_remap_cor")]
        for mq, lw, ls in ((1, 1.8, "-"), (0, 1.0, ":")):
            x, y = depth(sub, "PAN011#2#chr9", end, 180000, 2000, mq)
            a.plot(x, y, color=c, lw=lw, ls=ls, label=f"{lab}, {'MAPQ >= 1' if mq else 'all reads'}")
    a.set_xlim(X0, X1); a.set_ylabel(f"{nm} depth", fontsize=10); clean(a); a.axvspan(SW, 0, color=RED, alpha=0.07, lw=0)
    if i == 0: hl = a.get_legend_handles_labels()[0]; a.tick_params(labelbottom=False)
    else: a.set_xlabel("distance to the chr9q end (kb); read depth in 2 kb bins; MAPQ 0 = the read fits equally well somewhere else", fontsize=9.5); a.legend(handles=hl, frameon=False, fontsize=8, loc="lower left", ncol=2)
fig.legend(handles=ks_handles(leg_c, leg_s, 0.3), frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.835, 0.4), title="KaryoScope (last 12 kb)", title_fontsize=8.5)
fig.savefig(f"{O}/5a_end_fix_PAN011_chr9q_{VL}.png", dpi=DPI, facecolor=SURF); plt.close(fig); log(f"wrote {O}/5a_end_fix_PAN011_chr9q_{VL}.png")
# ---------- 22q
X0, X1 = -30, 4; cut = -(R22 - CUT) / 1000
fig = plt.figure(figsize=(W, H))
title(fig, f"PAN027 (mother) h1 (maternal), chr22q end: released vs corrected ({VL})",
      f"We removed the last {(R22 - CUT):,} bp, after the end of the telomere, where the reads stop. x = distance to the released chromosome end")
gs = fig.add_gridspec(5, 1, left=0.2, right=0.77, top=0.85, bottom=0.07, height_ratios=[0.6, 1.0, 0.8, 3.2, 1.0], hspace=0.4)
a0 = fig.add_subplot(gs[0]); a0.set_xlim(X0, X1); a0.set_ylim(-0.6, 1.6); a0.axis("off")
for y, lab in ((1, "released"), (0, "corrected")):
    a0.add_patch(Rectangle((X0, y - 0.25), cut - X0, 0.5, fc=LIGHT, ec="none")); a0.text(X0 - 0.3, y, lab, ha="right", va="center", fontsize=10, color=INK2)
a0.add_patch(Rectangle((cut, 0.75), -cut, 0.5, fc=RED, ec="none", alpha=0.85)); a0.text(cut + 0.2, 1.45, f"tail removed ({R22 - CUT:,} bp)", fontsize=9, color=RED, va="bottom")
leg_c, leg_s = {}, {}
a1 = fig.add_subplot(gs[1]); ks_rows(a1, [("released", "rel_PAN027_h1_chr22q", 40000, False), ("corrected", "cor_PAN027_h1_chr22q", 40000, False, cut)], X0, X1, leg_c, leg_s)
a1.set_yticks([1.05, 0.05]); a1.set_yticklabels(["released", "corrected"], fontsize=9); a1.tick_params(labelbottom=False)
a1.set_title("KaryoScope (KS): chromosome (top) and telomere / TAR1 (bottom)", loc="left", fontsize=10, color=INK2)
b = [r for r in tsv(f"{F}/chr22q_bins.tsv") if int(r["bin_start_bp_from_end"]) < 30000]; xb = [-(int(r["bin_start_bp_from_end"]) + 250) / 1000 for r in b]
a2 = fig.add_subplot(gs[2]); a2.bar(xb, [float(r["TTAGGG_pct"]) for r in b], width=0.45, color=GRAY); a2.set_ylabel("TTAGGG %", fontsize=10)
a2.set_xlim(X0, X1); a2.set_ylim(0, 105); clean(a2); a2.tick_params(labelbottom=False)
a3 = fig.add_subplot(gs[3]); te = tsv(f"{F}/chr22q_tip_read_ends.tsv"); ANC = -30.0
te.sort(key=lambda r: (r["label"] != "hifi", int(r["anchor_to_read_end"])))
n_end = collections.Counter()
for y, r in enumerate(te):
    e, al = ANC + int(r["anchor_to_read_end"]) / 1000, ANC + int(r["anchor_to_aligned_end"]) / 1000
    c = BLUE if r["label"] == "ont" else ORANGE
    a3.plot([X0, min(al, e)], [y, y], color=c, lw=1.6, solid_capstyle="butt")
    if e > al + 0.05: a3.plot([al, e], [y, y], color=c, lw=1.6, alpha=0.3, solid_capstyle="butt")
    a3.plot([e], [y], marker="|", color=INK, ms=4, mew=0.9)
    kk = "near" if abs(e - cut) <= 1.5 else ("past" if e > cut + 1.5 else "before"); n_end[(r["label"], kk)] += 1
    if kk == "past" and float(r["at_last2k"]) >= 0.95: n_end[(r["label"], "past_AT95")] += 1
log(f"22q reads: {dict(n_end)}")
a3.axvspan(cut - 1.5, cut + 1.5, color=RED, alpha=0.08, lw=0); a3.set_xlim(X0, X1); a3.set_ylim(-1, len(te)); a3.set_yticks([]); clean(a3, False); a3.grid(False)
a3.set_ylabel("reads from 30 kb\nbefore the released end", fontsize=10); a3.tick_params(labelbottom=False)
hn = sum(v for (l, kk), v in n_end.items() if l == "hifi" and kk in ("near", "past", "before")); on = sum(v for (l, kk), v in n_end.items() if l == "ont" and kk in ("near", "past", "before"))
lens = sorted(int(r["read_len"]) for r in te if r["label"] == "hifi")
a3.text(1.01, 0.45, f"ONT: {n_end[('ont', 'near')]} of {on} reads end\nwithin 1.5 kb of the new end,\n{n_end[('ont', 'past')]} go further\n({n_end[('ont', 'past_AT95')]} of them end in >= 95% A+T)", transform=a3.transAxes, fontsize=9, color=BLUE, va="center")
a3.text(1.01, 0.12, f"HiFi: {hn} reads ({lens[0] // 1000}-{lens[-1] // 1000} kb long),\n{n_end[('hifi', 'near')] + n_end[('hifi', 'past')]} reach the new end", transform=a3.transAxes, fontsize=9, color=ORANGE, va="center")
a3.legend(handles=[Line2D([], [], color=BLUE, lw=2, label="ONT read, aligned part"), Line2D([], [], color=ORANGE, lw=2, label="HiFi read, aligned part"),
                   Line2D([], [], color=GRAY, lw=2, alpha=0.5, label="read past the alignment (soft clip)"), Line2D([], [], color=INK, marker="|", ls="", label="end of the read")],
          frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(1.01, 1.02))
a4 = fig.add_subplot(gs[4]); a4.bar([x - 0.11 for x in xb], [int(r["merqury_kmers_original"]) for r in b], width=0.22, color=GRAY, label="released")
a4.bar([x + 0.11 for x in xb], [int(r["merqury_kmers_corrected"]) for r in b], width=0.22, color=BLUE, label="corrected")
a4.set_ylabel("merqury\nerror k-mers", fontsize=10); a4.set_xlim(X0, X1); clean(a4); a4.legend(frameon=False, fontsize=8.5, loc="upper left")
a4.set_xlabel("distance to the released chr22q end (kb); TTAGGG and k-mers in 500 bp bins")
for a in (a2, a3, a4): a.axvline(cut, color=RED, lw=1.5)
fig.legend(handles=ks_handles(leg_c, leg_s, 1), frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.78, 0.86), ncol=1, title="KaryoScope", title_fontsize=8.5)
fig.savefig(f"{O}/5b_end_fix_PAN027_chr22q_{VL}.png", dpi=DPI, facecolor=SURF); plt.close(fig); log(f"wrote {O}/5b_end_fix_PAN027_chr22q_{VL}.png")
