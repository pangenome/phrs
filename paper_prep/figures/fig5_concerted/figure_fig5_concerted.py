#!/usr/bin/env python3
"""Figure 5 - concerted evolution of human subtelomeres.

a  Three-tier structure: for each Leiden community, divergence among its member arms divided by their
   allelic divergence. 1.0 = non-homologous copies as similar as alleles.
b  Allelic versus paralogous divergence, cumulative over aligned base pairs.
c  Paralogous/allelic ratio against distance from the telomere, one vote per chromosome arm; the first
   ~6 kb is excluded (TERRA promoter array, ratio undefined). Coloured: the median of each community over its
   chromosome ends, computed as in Extended Data Fig. 5b.
d  Copy trees of four duplicon families (point neighbour-joining topology, arbitrary root, as Extended Data
   Fig. 8): the acrocentric short-arm repeat, DDX11L and OR4G (copies of different ends interleave) and
   TUBB8 (each end forms its own clade). The strip under each tree gives the arm of each copy.

Inputs are listed in sources.tsv. Run from this directory: python3 figure_fig5_concerted.py
"""
import json, csv, os, re, statistics as st
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
PLAIN = FuncFormatter(lambda v, _: f"{v:g}")  # log axes labelled 1, 10, 100, not 10^0, 10^1, 10^2
# Sizes for a 13 in wide figure printed at about 7 in: 13 pt here prints at about 7 pt
plt.rcParams.update({"font.size": 14, "axes.labelsize": 15, "xtick.labelsize": 13, "ytick.labelsize": 13,
                     "legend.fontsize": 12,
                     # sans font of the other paper figures (Nimbus Sans = Helvetica metrics), also for the 10^-4 tick labels
                     "font.family": "Nimbus Sans", "mathtext.fontset": "custom", "mathtext.rm": "Nimbus Sans",
                     "mathtext.it": "Nimbus Sans:italic", "mathtext.bf": "Nimbus Sans:bold"})
FS_TICK, FS_TITLE, FS_NOTE, FS_VAL = 13, 16, 12, 11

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

fig = plt.figure(figsize=(13.0, 13.5))
gs = fig.add_gridspec(3, 2, hspace=0.74, wspace=0.42, height_ratios=[1, 1, 0.9])
gs.update(bottom=0.04)

# ---- a: tiers
ax = fig.add_subplot(gs[0, 0])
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
ax.scatter([r[1] for r in rows], list(ys), s=70,
           c=[TIER.get(r[0], "#7f7f7f") for r in rows], zorder=3)
ax.axvline(1.0, color="k", lw=1.2)
ax.set_yticks(list(ys))
ax.set_yticklabels([f"{r[0]}  ({r[2]} pair{'s' if r[2]>1 else ''})" for r in rows], fontsize=FS_TICK)
ax.set_xscale("log"); ax.set_xlim(0.85, 120); ax.set_ylim(-0.6, len(rows) - 0.2)
ax.xaxis.set_major_formatter(PLAIN)
ax.set_xlabel("divergence among member arms / allelic divergence")
ax.set_title(" ", fontsize=FS_TITLE, loc="left")  # no in-figure title (paper style); the blank keeps the layout and the panel-letter positions
ax.text(1.12, 0.5, "complete mixing: acrocentric short arms, PAR1", fontsize=FS_NOTE, color="#555555", va="center")
_row = {r[0]: i for i, r in enumerate(rows)}  # tier labels sit on the C11 and C5 rows
ax.text(5.0, _row["C11"], "cohesive", fontsize=FS_NOTE, color="#555555", va="center")
ax.text(16.0, _row["C5"], "facultative", fontsize=FS_NOTE, color="#555555", va="center")
_c4 = [i for i, r in enumerate(rows) if r[0] == "C4"]
if _c4:
    ax.text(rows[_c4[0]][1] * 1.14, _c4[0] + 0.3, "residual\n(forced\npairing)", fontsize=FS_NOTE, color="#4d4d4d", va="top")  # top-aligned inside the frame

# ---- b: ECDF allelic vs paralogous
ax = fig.add_subplot(gs[0, 1])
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
    ax.plot(xs, ys, color=col, lw=1.8,
            label=f"{lab}\nmedian {cls[key]['d_sub_median_record']*100:.2f}%")
ax.set_xscale("log"); ax.set_xlim(1e-4, 0.2)
ax.set_xlabel("substitution divergence"); ax.set_ylabel("cumulative fraction of aligned bp")
ax.set_title(" ", fontsize=FS_TITLE, loc="left")  # no in-figure title (paper style); the blank keeps the layout and the panel-letter positions
ax.legend(loc="lower right", frameon=False)  # two-line labels keep it right of the paralogous curve

# ---- c: ratio vs distance
ax = fig.add_subplot(gs[1, :])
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
    if len(xs) >= 5: ax.plot(xs, ys, color="#b0b0b0", lw=0.4, alpha=0.15, zorder=1)  # lighter than before (meeting 2026-12-08: less overplotting)
ax.plot([], [], color="#b0b0b0", lw=1, label="one arm")
ax.plot(mx, my, color="k", lw=2.4, zorder=6, label="median over arms")
# community medians over chromosome ends, as Extended Data Fig. 5b (figure_ed6_telomere_profile.py): same JSON, ends with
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
    ax.plot(bx, by, color=TIER[c], lw=1.5, zorder=5, label=CLAB[c])
    print(f"Fig. 4c {c}: {len(sub)} ends, {len(bx)} bins")
SD["c"] = [("arm", "from_kb", "to_kb", "paralogous_over_allelic_ratio")] + [(a, x["from_kb"], x["to_kb"], x["ratio"]) for a, rr in sorted(arms.items()) if sum(1 for x in rr if x.get("ratio") and x["from_kb"] >= MASK) >= 5 for x in rr if x.get("ratio") and x["from_kb"] >= MASK]  # the drawn arms
SD["c_median"] = [("bin_mid_kb", "median_ratio_over_arms")] + list(zip(mx, my))
ax.axvspan(1, MASK, facecolor="#eeeeee", hatch="///", edgecolor="#888888", lw=0)
ax.text(1.15, 0.68, "TERRA\npromoter array,\nexcluded", fontsize=FS_NOTE - 1, va="bottom",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=1.5))
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.35, 60); ax.set_xlim(1, 600)  # 0.35, not 0.6: the C14 median dips to 0.39
for z in (ax.xaxis, ax.yaxis): z.set_major_formatter(PLAIN); z.set_minor_formatter(NullFormatter())
ax.hlines(1.0, MASK, 600, color="k", lw=0.8, ls=":")
ax.text(60, 0.85, "paralogous = allelic", fontsize=FS_NOTE - 1, va="top")  # below the curves, which run near 1 from 6 to 50 kb
ax.set_xlabel("distance from the telomere (kb)")
ax.set_ylabel("paralogous / allelic ratio")
ax.set_title(" ", fontsize=FS_TITLE, loc="left")  # no in-figure title (paper style); the blank keeps the layout and the panel-letter positions
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=5, fontsize=FS_VAL, frameon=False)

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
td = gs[2, :].subgridspec(3, 4, height_ratios=[0.42, 1, 0.09], hspace=0.04, wspace=0.22)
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
    ax, axs = fig.add_subplot(td[1, k]), fig.add_subplot(td[2, k])
    for xs, ys in segs: ax.plot(xs, ys, color="#444", lw=0.3)
    axs.bar(range(n), [1] * n, width=1.0, color=[cm[x] for x in arm], linewidth=0)
    for z in (ax, axs):
        z.set_xlim(-0.5, n - 0.5); z.set_xticks([]); z.set_yticks([])
        for sp in z.spines.values(): sp.set_visible(False)
    name = {"ACRO_P_REPEAT": "Acrocentric short-arm repeat"}.get(fam, fam)
    ax.set_title(f"{name}\n{n} copies\n{mono} of {len(arms)} ends own a clade", fontsize=FS_NOTE, loc="left")
    if k == 0:
        ax.text(0, 1.62, " ", transform=ax.transAxes, fontsize=FS_TITLE, ha="left", va="bottom")  # no in-figure title
    for i, x in enumerate(arms):
        axs.text((i % 6) / 6, -0.5 - 1.6 * (i // 6), short(x), color=cm[x], transform=axs.transAxes,
                 ha="left", va="top", fontweight="bold", fontsize=FS_VAL)

fig.savefig("figure_fig5_concerted.pdf", dpi=200, bbox_inches="tight", pad_inches=0.2)
fig.savefig("figure_fig5_concerted.png", dpi=200, bbox_inches="tight", pad_inches=0.2)
import openpyxl
wb = openpyxl.Workbook(); wb.remove(wb.active)
for k in ("a", "b", "c", "c_median", "c_community", "d"):
    v = SD[k]; ws = wb.create_sheet(f"Fig4{k}")
    for r in v: ws.append(list(r))
SDF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../submission/source_data/Source_Data_Fig4.xlsx"); wb.save(SDF)
print("wrote figure_fig5_concerted.pdf/.png and " + SDF + " (sheets " + ", ".join(f"Fig4{k} {len(v) - 1} rows" for k, v in SD.items()) + ")")
