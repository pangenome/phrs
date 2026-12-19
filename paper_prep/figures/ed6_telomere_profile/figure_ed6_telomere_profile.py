#!/usr/bin/env python3
"""Extended Data Fig. 6 (submission numbering since 2026-12-19, the file names carry the ED6 of an older draft) - paralog/allelic divergence as a function of distance from the telomere.

Panel A: per-arm curves from histogram medians (robust to heavy tails), plus the cohort median.
Panel B: one curve per individual chromosome end (weighted ratios; texture, not magnitude), with
         community medians overlaid.
Panel C: per-arm median ratio grouped by community tier.

The first ~6 kb is masked throughout: allelic divergence there is 0.3-2.5% versus 0.09-0.16% in the
interior, which cannot be orthologous divergence, so the denominator is invalid and those values are
not plotted.

Inputs (see sources.tsv):
  /moosefs/erikg/phrs_tmp/telomere_end_curves.json   (scripts/ci/telomere_end_ratio_curves.py)
  arm-level Leipzig k=15 assignments (see sources.tsv)
Run from this directory: python3 figure_ed6_telomere_profile.py
"""
import json, os, random, sys, statistics as st
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter
# Print size and text sizes of submission/scripts/figures/fig_style.py (1 pt here = 1 pt on the page, Nimbus Sans):
# axis titles 7 pt, ticks 6 pt, legends 6 pt.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../submission/scripts/figures"))
import fig_style as FS
FS.setup()
PLAIN = FuncFormatter(lambda v, _: f"{v:g}")  # log axes labelled 1, 10, 100, not 10^0, 10^1, 10^2 (as Fig. 4)


def plain(*axes):
    for z in axes: z.set_major_formatter(PLAIN); z.set_minor_formatter(NullFormatter())

J = os.environ.get("ED6_JSON", "/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/telomere_end_curves.json")  # final set (the submission used /moosefs/erikg/phrs_tmp/telomere_end_curves.json)
K15 = os.environ.get("ED6_K15", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "../../../data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"))  # 754-seed partition
MASK = 6.0
# canonical paper community palette (submission/scripts/figures/make_fig2a_pggb_layout.R)
TIERS = {"C7": "#E6AB02", "C15": "#B15928", "C14": "#6A3D9A",
         "C3": "#1B9E77", "C8": "#A6761D", "C11": "#FB9A99", "C1": "#2E6FBB"}
LAB = {"C7": "C7 acrocentric", "C15": "C15 PAR1", "C14": "C14 PAR2",
       "C3": "C3 (3q/11p/15q/19p)", "C8": "C8 (7p/9q/16q)", "C11": "C11 (1p/5q/6q/8p)", "C1": "C1 (4q/10q)"}
d = json.load(open(J)); comm = {l.split("\t")[0]: l.split("\t")[1] for l in open(K15).read().splitlines()[1:]}
arms, ends = d["arms"], d["ends"]

# Geometry in pt from the top-left (fig_style.Canvas), full text width: a and b frames of the same size, c narrower
CW, CH = 337.0, 154.0   # 337 bp = 338.3 pt, within \textwidth (338.6 pt)
Y, H = 10.0, 80.0
XA, F, XB, XC, FC = 30.0, 88.0, 148.0, 269.0, 66.0
cv = FS.Canvas(CW, CH); fig = cv.fig
axA, axB, axC = cv.ax(XA, Y, F, H), cv.ax(XB, Y, F, H), cv.ax(XC, Y, FC, H)
cv.letter("a", 0, Y - 9); cv.letter("b", XB - 25, Y - 9); cv.letter("c", XC - 29, Y - 9)  # 5 pt clear of the frame on the left

# ---- A: per-arm, histogram medians
xall, yall = [], []
for arm, rows in arms.items():
    r = [x for x in rows if x.get("ratio") and x["from_kb"] >= MASK]
    if len(r) < 5: continue
    xs = [(x["from_kb"] + x["to_kb"]) / 2 for x in r]; ys = [x["ratio"] for x in r]
    axA.plot(xs, ys, color="#9a9a9a", lw=0.3, alpha=0.45, zorder=2)
# cohort median per bin over arm medians
bins = sorted({(x["from_kb"], x["to_kb"]) for rows in arms.values() for x in rows if x["from_kb"] >= MASK})
mx, my = [], []
for lo, hi in bins:
    vals = [x["ratio"] for rows in arms.values() for x in rows
            if x.get("ratio") and x["from_kb"] == lo]
    if len(vals) >= 10:
        mx.append((lo + hi) / 2); my.append(st.median(vals))
axA.plot(mx, my, color="black", lw=1.6, zorder=6, label="cohort median over arms")
axA.axvspan(0, MASK, facecolor="#d9d9d9", hatch="///", edgecolor="#999999", lw=0, alpha=0.55, zorder=0)  # facecolor, not color: color= overrode edgecolor and hid the hatch
axA.set_xscale("log"); axA.set_yscale("log"); axA.set_ylim(0.35, 60)  # as Fig. 4c
axA.set_xlim(left=1)  # x axis from 1 kb so the masked 0-6 kb zone (hatched) is visible on the log axis
plain(axA.xaxis, axA.yaxis)
axA.set_xlabel("distance from telomere (kb)"); axA.set_ylabel("paralog / allelic ratio")
axA.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.3), frameon=False)  # below the panel (paper style)

# ---- B: per-end spaghetti + community medians
usable = {k: [r for r in v if r.get("ratio") and r["from_kb"] >= MASK] for k, v in ends.items()}
usable = {k: v for k, v in usable.items() if len(v) >= 6}
random.seed(3)
for k in random.sample(sorted(usable), min(350, len(usable))):
    axB.plot([(r["from_kb"] + r["to_kb"]) / 2 for r in usable[k]], [r["ratio"] for r in usable[k]],
             color="#c0c0c0", lw=0.3, alpha=0.3, zorder=1)
for c, col in TIERS.items():
    sub = [v for k, v in usable.items() if comm.get(k.split("|")[1]) == c]
    if len(sub) < 3: continue
    bx, by = [], []
    for lo, hi in bins:
        vals = [r["ratio"] for v in sub for r in v if r["from_kb"] == lo]
        if len(vals) >= 20:
            bx.append((lo + hi) / 2); by.append(st.median(vals))
    axB.plot(bx, by, color=col, lw=1.0, zorder=5, label=LAB[c])
axB.axvspan(0, MASK, facecolor="#d9d9d9", hatch="///", edgecolor="#999999", lw=0, alpha=0.55, zorder=0)  # facecolor, not color: color= overrode edgecolor and hid the hatch
axB.set_xscale("log"); axB.set_yscale("log"); axB.set_ylim(0.35, 60)  # 0.35: the C14 median dips to 0.39
axB.set_xlim(left=1)
plain(axB.xaxis, axB.yaxis)
axB.set_xlabel("distance from telomere (kb)"); axB.set_ylabel("paralog / allelic ratio")
print("panel B: %d of %d usable ends drawn" % (min(350, len(usable)), len(usable)))  # no panel titles (removed 2026-12-17): the caption describes each panel
axB.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.3), ncol=2, frameon=False)  # below the axes: inside, it covered the C7, C15 and C14 curves at 100-300 kb

# ---- C: per-arm median ratio by tier
data, labs, cols = [], [], []
for c in ["C7", "C15", "C14", "C1", "C11", "C3", "C8"]:
    vals = []
    for arm, rows in arms.items():
        if comm.get(arm) != c: continue
        v = [x["ratio"] for x in rows if x.get("ratio") and x["from_kb"] >= 10]
        if len(v) >= 5: vals.append(st.median(v))
    if vals: data.append(vals); labs.append(c); cols.append(TIERS[c])
other = []
for arm, rows in arms.items():
    if comm.get(arm) in TIERS: continue
    v = [x["ratio"] for x in rows if x.get("ratio") and x["from_kb"] >= 10]
    if len(v) >= 5: other.append(st.median(v))
if other: data.append(other); labs.append("other"); cols.append("#777777")
bp = axC.boxplot(data, patch_artist=True, widths=0.62, showfliers=False)
for p, c in zip(bp["boxes"], cols): p.set_facecolor(c); p.set_alpha(0.55)
for m in bp["medians"]: m.set_color("black"); m.set_linewidth(1.0)
for k in ("whiskers", "caps"):
    for z in bp[k]: z.set_linewidth(FS.FRAME_LW)
for p in bp["boxes"]: p.set_linewidth(FS.FRAME_LW)
axC.set_xticks(range(1, len(labs) + 1)); axC.set_xticklabels(labs, rotation=90)  # 8 labels in 66 pt: vertical
axC.axhline(1, color="k", ls=":", lw=0.8)
axC.set_yscale("log"); plain(axC.yaxis); axC.set_ylabel("per-arm median ratio\n(>=10 kb)", linespacing=1.0)
cv.save("figure_ed6_telomere_profile")
print("wrote figure_ed6_telomere_profile.pdf/.png  arms=%d ends=%d" % (len(arms), len(usable)))
