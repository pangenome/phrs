#!/usr/bin/env python3
"""Figure 5 - concerted evolution of human subtelomeres.

a  Three-tier structure: for each Leiden community, divergence among its member arms divided by their
   allelic divergence. 1.0 = non-homologous copies as similar as alleles.
b  Allelic versus paralogous divergence, cumulative over aligned base pairs.
c  Paralogous/allelic ratio against distance from the telomere, one vote per chromosome arm; the first
   ~6 kb is excluded (TERRA promoter array, ratio undefined).
d  Copy trees of four duplicon families (point neighbour-joining topology, arbitrary root, as Extended Data
   Fig. 8): the acrocentric short-arm repeat, DDX11L and OR4G (copies of different ends interleave) and
   TUBB8 (each end forms its own clade). The strip under each tree gives the arm of each copy.
The former panel d (candidate competition at the daughter's paternal chr9q) is drawn by this script as
Extended Data Fig. 7D (ED7D_candidates.pdf/.png), with its Source Data sheets in Source_Data_ED7.xlsx.

Inputs are listed in sources.tsv. Run from this directory: python3 figure_fig5_concerted.py
"""
import json, csv, os, re, statistics as st
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
PLAIN = FuncFormatter(lambda v, _: f"{v:g}")  # log axes labelled 1, 10, 100, not 10^0, 10^1, 10^2
# Sizes for a 13 in wide figure printed at about 7 in: 13 pt here prints at about 7 pt
plt.rcParams.update({"font.size": 14, "axes.labelsize": 15, "xtick.labelsize": 13, "ytick.labelsize": 13,
                     "legend.fontsize": 12})
FS_TICK, FS_TITLE, FS_NOTE, FS_VAL = 13, 16, 12, 11

# FIG5_INPUT_DIR: a local copy of the three inputs below (same file names), when /moosefs is not mounted
IN = os.environ.get("FIG5_INPUT_DIR")
HET = os.path.join(IN, "hprc_het_final.json") if IN else "/moosefs/erikg/phrs_tmp/hprc_het_final.json"
CUR = os.path.join(IN, "telomere_end_curves.json") if IN else "/moosefs/erikg/phrs_tmp/telomere_end_curves.json"
K15 = (os.path.join(IN, "hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv") if IN else
       os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.freq754.tsv"))  # 754-seed partition
HERE = os.path.dirname(os.path.abspath(__file__))
TREES = [(os.path.join(HERE, "../../../scripts/cladistics/duplicon_monophyly.json"), "ACRO_P_REPEAT")] + [
    (os.path.join(IN, "duplicon_monophyly_pangenome.json") if IN else
     "/moosefs/guarracino/HPRCv2/PHR_III/conversion/m1c_fam/duplicon_monophyly_pangenome.json", f)
    for f in ("DDX11L", "OR4G", "TUBB8")]
print(f"inputs: {HET} {CUR} {K15} {sorted({t[0] for t in TREES})}")
TIER = {"C7": "#c0392b", "C15": "#8e44ad", "C14": "#9b59b6", "C1": "#2a9d8f",
        "C11": "#1b6ca8", "C3": "#D95F02", "C8": "#E6AB02", "C2": "#7f7f7f", "C5": "#7f7f7f",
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
gs = fig.add_gridspec(3, 2, hspace=0.62, wspace=0.42, height_ratios=[1, 1, 0.9])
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
ax.set_title("a  three exchange regimes", fontsize=FS_TITLE, loc="left")
ax.text(1.12, 0.5, "complete mixing: acrocentric short arms, PAR1", fontsize=FS_NOTE, color="#c0392b", va="center")
_row = {r[0]: i for i, r in enumerate(rows)}  # tier labels sit on the C11 and C5 rows
ax.text(5.0, _row["C11"], "cohesive", fontsize=FS_NOTE, color="#1b6ca8", va="center")
ax.text(16.0, _row["C5"], "facultative", fontsize=FS_NOTE, color="#555555", va="center")
_c4 = [i for i, r in enumerate(rows) if r[0] == "C4"]
if _c4:
    ax.text(rows[_c4[0]][1] * 1.15, _c4[0], "residual\n(forced pairing)", fontsize=FS_NOTE, color="#4d4d4d", va="center")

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
            label=f"{lab}, median {cls[key]['d_sub_median_record']*100:.2f}%")
ax.set_xscale("log"); ax.set_xlim(1e-4, 0.2)
ax.set_xlabel("substitution divergence"); ax.set_ylabel("cumulative fraction of aligned bp")
ax.set_title("b  homologues versus non-homologues", fontsize=FS_TITLE, loc="left")
ax.legend(loc="lower right")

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
    if len(xs) >= 5: ax.plot(xs, ys, color="#b0b0b0", lw=0.4, alpha=0.25)
ax.plot([], [], color="#b0b0b0", lw=1, label="one arm")
ax.plot(mx, my, color="k", lw=2.4, label="median, 48 arms")
SD["c"] = [("arm", "from_kb", "to_kb", "paralogous_over_allelic_ratio")] + [(a, x["from_kb"], x["to_kb"], x["ratio"]) for a, rr in sorted(arms.items()) if sum(1 for x in rr if x.get("ratio") and x["from_kb"] >= MASK) >= 5 for x in rr if x.get("ratio") and x["from_kb"] >= MASK]  # the drawn arms
SD["c_median"] = [("bin_mid_kb", "median_ratio_over_arms")] + list(zip(mx, my))
ax.axvspan(1, MASK, facecolor="#eeeeee", hatch="///", edgecolor="#888888", lw=0)
ax.text(1.15, 0.68, "TERRA\npromoter array,\nexcluded", fontsize=FS_NOTE - 1, va="bottom",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=1.5))
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(0.6, 60); ax.set_xlim(1, 600)
for z in (ax.xaxis, ax.yaxis): z.set_major_formatter(PLAIN); z.set_minor_formatter(NullFormatter())
ax.hlines(1.0, MASK, 600, color="k", lw=0.8, ls=":")
ax.text(40, 0.96, "paralogous = allelic", fontsize=FS_NOTE - 1, va="top")
ax.set_xlabel("distance from the telomere (kb)")
ax.set_ylabel("paralogous / allelic ratio")
ax.set_title("c  homogenization strongest nearest the telomere", fontsize=FS_TITLE, loc="left")
ax.legend(loc="lower right")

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
    SD["d"].extend((fam, i, t, a_) for i, (t, a_) in enumerate(zip(tips, arm)))
    ax, axs = fig.add_subplot(td[1, k]), fig.add_subplot(td[2, k])
    for xs, ys in segs: ax.plot(xs, ys, color="#444", lw=0.3)
    axs.bar(range(n), [1] * n, width=1.0, color=[cm[x] for x in arm], linewidth=0)
    for z in (ax, axs):
        z.set_xlim(-0.5, n - 0.5); z.set_xticks([]); z.set_yticks([])
        for sp in z.spines.values(): sp.set_visible(False)
    name = {"ACRO_P_REPEAT": "acrocentric short-arm repeat"}.get(fam, fam)
    ax.set_title(f"{name}\n{n} copies\n{mono} of {len(arms)} ends own a clade", fontsize=FS_NOTE, loc="left")
    if k == 0:
        ax.text(0, 1.62, "d  copies of different ends share clades, unlike TUBB8", transform=ax.transAxes,
                fontsize=FS_TITLE, ha="left", va="bottom")
    for i, x in enumerate(arms):
        axs.text((i % 6) / 6, -0.5 - 1.6 * (i // 6), short(x), color=cm[x], transform=axs.transAxes,
                 ha="left", va="top", fontweight="bold", fontsize=FS_VAL)

# ---- Extended Data Fig. 7D (former Fig. 5d): candidate competition at 9q, inside vs outside the tract
fig7 = plt.figure(figsize=(6.5, 4.5)); ax = fig7.add_subplot(111)
_cf = os.environ.get("FIG5D_CANDIDATES", "candidate_block_identity_9q.tsv")
cand = list(csv.DictReader(open(_cf), delimiter="\t"))
SD7 = {"ED7D": [tuple(cand[0].keys())] + [tuple(c.values()) for c in cand]}
_pw = os.environ.get("FIG5D_PER_WINDOW", os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../scripts/pedigree/fig5_v131_check/results/fig5d_competition/per_window.tsv"))
print(f"Fig. 5d inputs: {_cf}, {_pw}")
SD7["ED7D_windows"] = [tuple(l.rstrip("\n").split("\t")) for l in open(_pw)]  # per 2 kb window, best pair per candidate (fig5d_competition.sbatch)
cand = cand[::-1]
names = [c["candidate"].replace("DAD ", "PAN011 ") for c in cand]  # PEDIGREE_NAMING.md: PAN IDs in collaborator-facing figures
num = lambda x: None if x == "NA" else float(x)  # NA: no alignment in that region
tin = [num(c["tract_dice"]) for c in cand]
tout = [num(c["outside_dice"]) for c in cand]
y = range(len(cand)); h = 0.38; X0 = 0.975
for vals, off, col, lab in ((tin, h/2, "#1b6ca8", "inside the tract"), (tout, -h/2, "#9ecae1", "outside the tract")):
    ax.barh([i + off for i, v in zip(y, vals) if v is not None], [v for v in vals if v is not None], height=h, color=col,
            label=lab, edgecolor="white")
    for i, v in zip(y, vals):  # value at the bar end; below the axis start or missing: text at the axis start
        txt = "no alignment" if v is None else f"{v:.4f}" + (" (off scale)" if v < X0 else "")
        ax.text(X0 + 0.0002 if v is None or v < X0 else v + 0.00015, i + off, txt, va="center", fontsize=FS_VAL)
ax.set_yticks(list(y)); ax.set_yticklabels(names, fontsize=FS_TICK)
ax.set_xlim(X0, 1.0025); ax.set_xticks([0.976, 0.982, 0.988, 0.994, 1.0])
ax.set_xlabel("IMPG dice similarity to the daughter's paternal chr9q")
ax.set_title("his chr3q, not his other chr9q, is the next match", fontsize=FS_TITLE, loc="left")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False)
fig7.savefig(os.path.join(HERE, "ED7D_candidates.pdf"), bbox_inches="tight")
fig7.savefig(os.path.join(HERE, "ED7D_candidates.png"), dpi=200, bbox_inches="tight")

fig.suptitle("Concerted evolution of human subtelomeres: identical sequence at non-homologous ends,\n"
             "maintained without detectable exchange within a family", fontsize=15)
fig.savefig("figure_fig5_concerted.pdf", dpi=200, bbox_inches="tight")
fig.savefig("figure_fig5_concerted.png", dpi=200, bbox_inches="tight")
import openpyxl
wb = openpyxl.Workbook(); wb.remove(wb.active)
for k, v in SD.items():
    ws = wb.create_sheet(f"Fig5{k}")
    for r in v: ws.append(list(r))
SDF = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../submission/source_data/Source_Data_Fig5.xlsx"); wb.save(SDF)
S7 = os.path.join(HERE, "../../../submission/source_data/Source_Data_ED7.xlsx")
wb7 = openpyxl.load_workbook(S7)  # ED7B/ED7C sheets come from submission/scripts/make_pedigree_source_data.py
for k, v in SD7.items():
    if k in wb7.sheetnames: del wb7[k]
    ws = wb7.create_sheet(k)
    for r in v: ws.append(list(r))
wb7.save(S7)
print(f"wrote ED7D_candidates.pdf/.png, sheets {', '.join(SD7)} in {S7}")
print("wrote figure_fig5_concerted.pdf/.png and " + SDF + " (sheets " + ", ".join(f"Fig5{k} {len(v) - 1} rows" for k, v in SD.items()) + ")")
