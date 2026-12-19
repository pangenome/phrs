#!/usr/bin/env python3
"""Figure 4 (file names keep the old Figure 5 numbering) - concerted evolution of human subtelomeres.

a  Three-tier structure: for each Leiden community, divergence among its member arms divided by their
   allelic divergence. 1.0 = non-homologous copies as similar as alleles.
b  Allelic versus paralogous divergence, cumulative over aligned base pairs.
c  Paralogous/allelic ratio against distance from the telomere, one vote per chromosome arm; the first
   ~6 kb is excluded (TERRA promoter array: the ratio is computed there, but tandem-copy misalignment inflates the allelic denominator). Coloured: the median of each community over its
   chromosome ends, computed as in Extended Data Fig. 6b.
d  Copy trees of four duplicon families (point neighbour-joining topology, arbitrary root, as Extended Data
   Fig. 5): the acrocentric short-arm repeat, DDX11L and OR4G (copies of different ends interleave) and
   TUBB8 (each end forms its own clade). The strip under each tree gives the arm of each copy.

Inputs are listed in sources.tsv. Run from this directory: python3 figure_fig5_concerted.py
"""
import json, csv, os, re, sys, statistics as st
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
PLAIN = FuncFormatter(lambda v, _: f"{v:g}")  # log axes labelled 1, 10, 100, not 10^0, 10^1, 10^2
# Print size and text sizes of submission/scripts/figures/fig_style.py (1 pt here = 1 pt on the page, Nimbus Sans):
# axis titles 7 pt, ticks 6 pt, notes and legends 6 pt, dense labels (tree arm keys) 5 pt.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../submission/scripts/figures"))
import fig_style as FS
FS.setup()
FS_TICK, FS_NOTE, FS_VAL = FS.TICK, FS.TEXT, FS.SMALL

# FIG5_INPUT_DIR: a local copy of the four inputs below (same file names), when /moosefs is not mounted
IN = os.environ.get("FIG5_INPUT_DIR")
HET = os.path.join(IN, "hprc_het.json") if IN else "/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/hprc_het.json"  # final set (the submission used /moosefs/erikg/phrs_tmp/hprc_het_final.json)
CUR = os.path.join(IN, "telomere_end_curves.json") if IN else "/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/telomere_end_curves.json"  # final set
K15 = (os.path.join(IN, "hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv") if IN else
       os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"))  # 754-seed partition
HERE = os.path.dirname(os.path.abspath(__file__))
TREES = [(os.path.join(HERE, "../../../scripts/cladistics/duplicon_monophyly.json"), "ACRO_P_REPEAT")] + [
    (os.path.join(IN, "duplicon_monophyly_pangenome.json") if IN else
     "/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/dup_scipy/final/duplicon_monophyly_pangenome.json", f)
    for f in ("DDX11L", "OR4G", "TUBB8")]
print(f"inputs: {HET} {CUR} {K15} {sorted({t[0] for t in TREES})}")
# coloured communities in the canonical paper palette (submission/scripts/figures/make_fig2a_pggb_layout.R), greys unchanged
TIER = {"C7": "#E6AB02", "C15": "#B15928", "C14": "#6A3D9A", "C1": "#2E6FBB",
        "C11": "#FB9A99", "C3": "#1B9E77", "C8": "#A6761D", "C2": "#7f7f7f", "C5": "#7f7f7f",
        "C6": "#7f7f7f", "C12": "#7f7f7f", "C4": "#4d4d4d"}

d = json.load(open(HET)); cur = json.load(open(CUR))
comm = {l.split("\t")[0]: l.split("\t")[1] for l in open(K15).read().splitlines()[1:]}
allp = d["pairs"]
for r in allp:
    r["d_median_record"] = float(r["d_median_record"])
par = [r for r in allp if r["arm_a"] != r["arm_b"]]
ALE = {r["arm_a"]: r["d_median_record"] for r in allp if r["arm_a"] == r["arm_b"]}
ch = lambda a: a.rsplit("_", 1)[0]

# Geometry in pt from the top-left (fig_style.Canvas), full text width. Frames of a and b have the same size,
# c spans from the left edge of a to the right edge of b, the four trees of d share that span.
XL, F, XB = 46.0, 123.0, 210.0            # a frame left, a/b frame width, b frame left
XR = XB + F                               # right edge of b and c
Y1, H1 = 10.0, 78.0                       # a/b frames (a: 12 rows of 6 pt labels need about 6 pt each)
Y2, H2 = Y1 + H1 + 34, 52.0               # c frame, under the two-line title of a
Y3 = Y2 + H2 + 52                         # d tree labels, under the c ticks, title and three legend rows
CW, CH = 337.0, Y3 + 28 + 28 + 5 + 2 + 18 + 2   # 337 bp = 338.3 pt, within \textwidth (338.6 pt)
cv = FS.Canvas(CW, CH); fig = cv.fig

# ---- a: tiers
ax = cv.ax(XL, Y1, F, H1); cv.letter("a", 0, Y1 - 9)
rows = []
for c in sorted(set(comm.values()), key=lambda z: int(z[1:])):
    arms = sorted(a for a, v in comm.items() if v == c)
    ia = [r["d_median_record"] for r in par
          if comm.get(r["arm_a"]) == c == comm.get(r["arm_b"]) and ch(r["arm_a"]) != ch(r["arm_b"])]
    if len(ia) < 1: continue
    al = [ALE[a] for a in arms if a in ALE]
    if not al: continue
    rows.append((c, st.median(ia) / st.median(al), len(ia), ",".join(arms)))
rows.sort(key=lambda r: r[1])
SD = {"a": [("community", "ratio_member_over_allelic", "member_pairs", "arms")] + list(rows)}  # Source Data, one sheet per panel
ys = range(len(rows))
ax.hlines(list(ys), 1.0, [r[1] for r in rows], color="#aaaaaa", lw=1)
ax.scatter([r[1] for r in rows], list(ys), s=14,
           c=[TIER.get(r[0], "#7f7f7f") for r in rows], zorder=3)
ax.axvline(1.0, color="k", lw=0.8)
ax.set_yticks(list(ys))
ax.set_yticklabels([f"{r[0]}  ({r[2]} pair{'s' if r[2]>1 else ''})" for r in rows], fontsize=FS_TICK)
ax.set_xscale("log"); ax.set_xlim(0.85, 120); ax.set_ylim(-0.6, len(rows) + 0.4)  # room above the top row for its note
ax.xaxis.set_major_formatter(PLAIN)
ax.set_xlabel("divergence among member arms /\nallelic divergence")
ax.text(1.12, 0.5, "complete mixing:\nacrocentric short arms, PAR1", fontsize=FS_NOTE, color="#555555", va="center", linespacing=1.0)
_row = {r[0]: i for i, r in enumerate(rows)}  # tier labels sit on the C11 and C5 rows
ax.text(5.0, _row["C11"], "cohesive", fontsize=FS_NOTE, color="#555555", va="center")
ax.text(16.0, _row["C5"], "facultative", fontsize=FS_NOTE, color="#555555", va="center")
_c4 = [i for i, r in enumerate(rows) if r[0] == "C4"]
if _c4:
    ax.text(rows[_c4[0]][1] * 0.9, _c4[0] + 0.75, "residual (forced pairing)", fontsize=FS_NOTE, color="#4d4d4d",
            ha="right", va="center")  # above the C4 line, left of its dot, inside the frame

# ---- b: ECDF allelic vs paralogous
ax = cv.ax(XB, Y1, F, H1); cv.letter("b", XB - 34, Y1 - 9)
cls = d["summary"]["classes"]
bpu = int(cls["allelic_between_indiv"].get("hist_bins_per_unit", 10000))
def pts(h): return [(i / bpu, w) for i, w in enumerate(h) if w]
def ecdf(p):
    tot = sum(w for _, w in p); xs, ys, run = [], [], 0.0
    for x, w in sorted(p):
        run += w; xs.append(x); ys.append(run / tot)
    return xs, ys
for key, lab, col in (("allelic_between_indiv", "allelic", "#4c72b0"),
                      ("paralog_inter_chrom", "paralogous", "#D95F02")):
    xs, ys = ecdf(pts(cls[key]["hist"]))
    SD.setdefault("b", [("class", "substitution_divergence", "cumulative_fraction_of_aligned_bp")]).extend((lab, x, y) for x, y in zip(xs, ys))
    ax.plot(xs, ys, color=col, lw=1.2,
            label=f"{lab}\nmedian {cls[key]['d_sub_median_record']*100:.2f}%")
ax.set_xscale("log"); ax.set_xlim(1e-4, 0.2)
ax.xaxis.set_major_formatter(PLAIN); ax.xaxis.set_minor_formatter(NullFormatter())  # 0.001, not 10^-3: superscripts print below 5 pt
ax.set_xlabel("substitution divergence"); ax.set_ylabel("cumulative fraction\nof aligned bp")
ax.legend(loc="lower right", frameon=False)  # two-line labels keep it right of the paralogous curve

# ---- c: ratio vs distance
ax = cv.ax(XL, Y2, XR - XL, H2); cv.letter("c", 0, Y2 - 9)
MASK = 6.0
arms = cur["arms"]
bins = sorted({(x["from_kb"], x["to_kb"]) for rr in arms.values() for x in rr if x["from_kb"] >= MASK})
mx, my = [], []
for lo, hi in bins:
    vals = [x["ratio"] for rr in arms.values() for x in rr if x.get("ratio") and x["from_kb"] == lo]
    if len(vals) >= 10:
        mx.append((lo + hi) / 2); my.append(st.median(vals))
for rr in arms.values():
    xs = [(x["from_kb"] + x["to_kb"]) / 2 for x in rr if x.get("ratio") and x["from_kb"] >= MASK]
    ys = [x["ratio"] for x in rr if x.get("ratio") and x["from_kb"] >= MASK]
    if len(xs) >= 5: ax.plot(xs, ys, color="#b0b0b0", lw=0.3, alpha=0.15, zorder=1)  # lighter than before (meeting 2026-12-08: less overplotting)
ax.plot([], [], color="#b0b0b0", lw=0.8, label="one arm")
ax.plot(mx, my, color="k", lw=1.6, zorder=6, label="median over arms")
# community medians over chromosome ends, as Extended Data Fig. 6b (figure_ed6_telomere_profile.py): same JSON, ends with
# >= 6 usable bins, communities with >= 3 ends, bins with >= 20 values
CLAB = {"C7": "C7 acrocentric", "C15": "C15 PAR1", "C14": "C14 PAR2", "C3": "C3 (3q/11p/15q/19p)",
        "C8": "C8 (7p/9q/16q)", "C11": "C11 (1p/5q/6q/8p)", "C1": "C1 (4q/10q)"}
usable = {k: [r for r in v if r.get("ratio") and r["from_kb"] >= MASK] for k, v in cur["ends"].items()}
usable = {k: v for k, v in usable.items() if len(v) >= 6}
SD["c_community"] = [("community", "bin_mid_kb", "median_ratio_over_ends", "ends_in_bin")]
for c in CLAB:
    sub = [v for k, v in usable.items() if comm.get(k.split("|")[1]) == c]
    if len(sub) < 3: continue
    bx, by = [], []
    for lo, hi in bins:
        vals = [r["ratio"] for v in sub for r in v if r["from_kb"] == lo]
        if len(vals) >= 20:
            bx.append((lo + hi) / 2); by.append(st.median(vals)); SD["c_community"].append((c, bx[-1], by[-1], len(vals)))
    ax.plot(bx, by, color=TIER[c], lw=1.0, zorder=5, label=CLAB[c])
    print(f"Fig. 4c {c}: {len(sub)} ends, {len(bx)} bins")
SD["c"] = [("arm", "from_kb", "to_kb", "paralogous_over_allelic_ratio")] + [(a, x["from_kb"], x["to_kb"], x["ratio"]) for a, rr in sorted(arms.items()) if sum(1 for x in rr if x.get("ratio") and x["from_kb"] >= MASK) >= 5 for x in rr if x.get("ratio") and x["from_kb"] >= MASK]  # the drawn arms
SD["c_median"] = [("bin_mid_kb", "median_ratio_over_arms")] + list(zip(mx, my))
ax.axvspan(1, MASK, facecolor="#eeeeee", hatch="///", edgecolor="#888888", lw=0)
ax.text(1.12, 0.62, "TERRA\npromoter array,\nexcluded", fontsize=FS_NOTE, va="bottom", linespacing=1.0,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=0.8))
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.35, 60); ax.set_xlim(1, 600)  # 0.35, not 0.6: the C14 median dips to 0.39
for z in (ax.xaxis, ax.yaxis): z.set_major_formatter(PLAIN); z.set_minor_formatter(NullFormatter())
ax.hlines(1.0, MASK, 600, color="k", lw=0.8, ls=":")
ax.text(60, 0.85, "paralogous = allelic", fontsize=FS_NOTE, va="top")  # below the curves, which run near 1 from 6 to 50 kb
ax.set_xlabel("distance from the telomere (kb)")
ax.set_ylabel("paralogous / allelic ratio")
ax.legend(loc="upper center", bbox_to_anchor=((CW / 2 - XL) / (XR - XL), -24 / H2), ncol=4, frameon=False, columnspacing=1.0)  # 24 pt under the frame: below ticks and title

# ---- d: copy trees of four duplicon families (code as scripts/cladistics/plot_duplicon_trees.py)
TOK = re.compile(r"\(|\)|,|:[-0-9.eE]+|;|[^(),:;]+")
def parse(s):
    toks, i = [t for t in TOK.findall(s.strip()) if not t.startswith(":")], 0
    def node():
        nonlocal i
        if toks[i] == "(":
            i += 1; kids = [node()]
            while toks[i] == ",": i += 1; kids.append(node())
            if toks[i] != ")": raise SystemExit(f"FATAL: newick parse error at token {i}: {toks[i]!r}")
            i += 1
            if i < len(toks) and toks[i] not in "(),;": i += 1
            return kids
        i += 1; return toks[i - 1]
    return node()
ntip = lambda t: 1 if isinstance(t, str) else sum(ntip(k) for k in t)
def draw(t, tips, segs):
    if isinstance(t, str): tips.append(t); return len(tips) - 1, 0
    kids = [draw(k, tips, segs) for k in t]; y = 1 + max(yk for _, yk in kids)
    for xk, yk in kids: segs.append(((xk, xk), (yk, y)))
    segs.append(((min(x for x, _ in kids), max(x for x, _ in kids)), (y, y)))
    return sum(x for x, _ in kids) / len(kids), y
COLS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22",
        "#17becf", "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5", "#c49c94", "#f7b6d2", "#c7c7c7"]
short = lambda x: x.replace("chr", "").replace("_parm", "p").replace("_qarm", "q")
TW, TG, TT, TH, TS = (XR - XL - 3 * 6.0) / 4, 6.0, 28.0, 28.0, 4.0     # tree width, gap, label, tree, strip heights
cv.letter("d", 0, Y3 - 3)
SD["d"] = [("family", "tip_order", "copy", "arm")]
for k, (path, fam) in enumerate(TREES):
    rec = json.load(open(path))["families"][fam]["regimes"]["regime_f8192"]["strata"]["all_blocks"]["arm"]
    tree = parse(rec["point_newick"]); n = rec["n_taxa"]
    if ntip(tree) == 2 * n and ntip(tree[0]) == n: tree = tree[0]  # Newick written before the to_newick fix
    tips, segs = [], []; draw(tree, tips, segs)
    if len(tips) != n or len(set(tips)) != n: raise SystemExit(f"FATAL: {fam}: {len(tips)} tips vs n_taxa {n}")
    arm = [t.split("|")[1].split("_", 1)[1] for t in tips]
    arms = sorted(set(arm), key=lambda x: (int(re.sub(r"\D", "", x.split("_")[0]) or 99), x))
    cm = {x: COLS[i] for i, x in enumerate(arms)}
    mono = sum(x["mono_point"] == 1 for x in rec["labels"].values())
    print(f"Fig. 5d {fam}: {n} copies, {len(arms)} arms, {mono} of {len(rec['labels'])} arms in one clade")
    SD["d"].extend(({"ACRO_P_REPEAT": "Acrocentric short-arm repeat"}.get(fam, fam), i, t, a_) for i, (t, a_) in enumerate(zip(tips, arm)))
    x0 = XL + k * (TW + TG)
    ax, axs = cv.ax(x0, Y3 + TT, TW, TH), cv.ax(x0, Y3 + TT + TH + 1, TW, TS)
    for xs, ys in segs: ax.plot(xs, ys, color="#444", lw=0.25)
    axs.bar(range(n), [1] * n, width=1.0, color=[cm[x] for x in arm], linewidth=0)
    for z in (ax, axs):
        z.set_xlim(-0.5, n - 0.5); z.set_xticks([]); z.set_yticks([])
        for sp in z.spines.values(): sp.set_visible(False)
    name = {"ACRO_P_REPEAT": "Acrocentric short-arm\nrepeat"}.get(fam, fam)  # two lines: one is wider than the tree
    fig.text(x0 / CW, 1 - Y3 / CH, f"{name}\n{n} copies\n{mono} of {len(arms)} ends own a clade",
             fontsize=FS_NOTE, ha="left", va="top", linespacing=1.1)  # tree label (family, copies, clades), not a panel title
    for i, x in enumerate(arms):   # arm key, 6 per row, 6 pt apart, from 2 pt under the strip
        fig.text((x0 + (i % 6) * TW / 6) / CW, 1 - (Y3 + TT + TH + 1 + TS + 2 + 6.0 * (i // 6)) / CH, short(x),
                 color=cm[x], ha="left", va="top", fontweight="bold", fontsize=FS_VAL)

cv.save("figure_fig5_concerted")
import openpyxl
wb = openpyxl.Workbook(); wb.remove(wb.active)
for k in ("a", "b", "c", "c_median", "c_community", "d"):
    v = SD[k]; ws = wb.create_sheet(f"Fig4{k}")
    for r in v: ws.append(list(r))
SDF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../submission/source_data/Source_Data_Fig4.xlsx"); wb.save(SDF)
print("wrote figure_fig5_concerted.pdf/.png and " + SDF + " (sheets " + ", ".join(f"Fig4{k} {len(v) - 1} rows" for k, v in SD.items()) + ")")
