#!/usr/bin/env python3
"""KaryoScope view of the flanks with candidate joins (flank_joins_read_check.tsv) plus longer ends (records of --fasta not
in the table: contig:start-end, q ends). One track per flank, telomere on the left: the KaryoScope HKS_human_CHM13_v2
chromosome of origin (smoothed, KaryoScope colors; labels shared by several chromosomes in light blue), telomeric repeat
(subtelomeric set: canonical or noncanonical telomere) in black and TAR1 in red with a black edge (drawn from the BED
intervals merged within 500 bp, blocks >= 500 bp, drawn at least 1/1000 of the axis wide), N runs hatched (KaryoScope fills them with the labels around them). The square left of the track has the color of the flank's own chromosome. Above: candidate joins (triangle
= N run, diamond = telomeric array) colored by the long-read verdict. Below: the paper PHR. Each bin gets the label of
its bp majority. Pages: wrong join, undecided, correct, deep ends (--by-signature: telomeric array + N run, telomeric array, N run by verdict, deep ends)."""
import argparse, collections, re
import numpy as np
import matplotlib.transforms as mtransforms
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--bed-prefix", required=True, help="<prefix>.<feature_set>.smoothed.bed")
ap.add_argument("--colors", required=True)
ap.add_argument("--table", required=True)
ap.add_argument("--fasta", required=True, help="FASTA of the table flanks and the deep ends")
ap.add_argument("--out", required=True, help="output prefix (.pdf and .pageN.png)")
ap.add_argument("--align", choices=["none", "n", "join", "auto"], default="none", help="shift each track so that x = 0 is the telomere-side start of its first N run (n), its first wrong or unresolved join (join, else its first join), or (auto, with --by-signature) its internal telomeric array (first block >= 500 bp starting >= 2 kb from the end) on the telomeric-array pages and its first N run on the N-run pages; deep ends are not shifted")
ap.add_argument("--zoom-kb", type=float, default=0, help="no shift: x from the telomere to this many kb (e.g. 300) to give the called PHRs more room; PHRs that run past it get an arrow at the right edge (deep page unchanged)")
ap.add_argument("--q-right", action="store_true", help="with --align: mirror q ends so that their telomere side is on the right (x = anchor - distance), p ends keep it on the left")
ap.add_argument("--by-signature", action="store_true", help="pages by join signature (telomeric array + N run, telomeric array alone, N run alone by verdict) instead of by verdict")
a = ap.parse_args()
SETS = ["chromosome", "subtelomeric"]
TEL = {"canonical_telomere", "noncanonical_telomere"}
VCOL = {"spanned": "#1a9850", "end_at_join": "#d73027", "no_reads_tel": "#d73027", "no_reads_far": "#fdae61",
        "not_spanned": "#fdae61"}
col = {}
for l in open(a.colors):
    fs, ft, c = l.rstrip("\n").split("\t")
    if fs != "feature_set":
        col[fs, ft] = c
for fs in SETS:
    col[fs, "novel"] = "#C8C8C8"; col[fs, "."] = "#FFFFFF"

lines = open(a.table).read().splitlines(); hdr = lines[0].split("\t")
tab = {x[0]: dict(zip(hdr, x)) for x in (l.split("\t") for l in lines[1:])}
fa, name, seq = {}, None, []
for l in open(a.fasta):
    if l.startswith(">"):
        if name:
            fa[name] = "".join(seq)
        name, seq = l[1:].split()[0], []
    else:
        seq.append(l.strip().upper())
fa[name] = "".join(seq)
missing = set(tab) - set(fa)
if missing:
    raise SystemExit(f"FATAL: {len(missing)} table flanks not in --fasta")
deep = {k: v for k, v in fa.items() if k not in tab}
nruns = {k: [(m.start(), m.end()) for m in re.finditer("N+", v)] for k, v in fa.items()}
NAME = re.compile(r"^([^#]+#[^#]+)#[^:]+:(\d+)-(\d+)(?:_(chr[0-9XY]+)_(parm|qarm))?$")
DEEP_LAB = {"HG03521#2": "chr3q", "HG02922#1": "chrXq"}
length = {nm: len(s) for nm, s in fa.items()}
print(f"{len(tab)} flanks in the table, {len(deep)} deep ends")

labs = {fs: {} for fs in SETS}
iv = {fs: collections.defaultdict(list) for fs in SETS}
for fs in SETS:
    n = 0
    for l in open(f"{a.bed_prefix}.{fs}.smoothed.bed"):
        c, s, e, f = l.split("\t")[:4]
        if c in length:
            iv[fs][c].append((int(s), int(e), labs[fs].setdefault(f.strip(), len(labs[fs])))); n += 1
    miss = [k for k in labs[fs] if (fs, k) not in col]
    print(f"{fs}: {n} intervals, {len(labs[fs])} labels, without a KaryoScope color: {miss or 'none'}")
    if miss:
        raise SystemExit(f"FATAL: labels without a color in {fs}: {miss}")


def binned(nm, fs, B):
    L = length[nm]; nl = len(labs[fs]) + 1; arr = np.full(L, nl - 1, np.int32)  # last id = not annotated
    for s, e, k in iv[fs][nm]:
        arr[s:e] = k
    q = nm.endswith("_qarm") or nm in deep
    nb = L // B; arr = arr[L - nb * B:][::-1] if q else arr[:nb * B]  # telomere first; the partial bin is dropped at the far end
    cnt = np.bincount(np.arange(nb * B) // B * nl + arr, minlength=nb * nl).reshape(nb, nl)
    return cnt.argmax(1)  # bin i covers distance i*B..(i+1)*B from the telomere


inv = {fs: {v: k for k, v in labs[fs].items()} for fs in SETS}


def segments(b, B, keep):
    runs = np.flatnonzero(np.diff(np.r_[-1, b, -1]) != 0); segs = collections.defaultdict(list)
    for i0, i1 in zip(runs[:-1], runs[1:]):
        if keep(b[i0]):
            segs[b[i0]].append((i0 * B, (i1 - i0) * B))
    return segs


def draw(ax, nm, y, B, label, own, phr_bp, marks):
    used = set(); h = 0.6
    for k, v in segments(binned(nm, "chromosome", B), B, lambda k: True).items():
        f = inv["chromosome"].get(k, "."); ax.broken_barh(v, (y - h / 2, h), facecolors=col["chromosome", f], edgecolor="none")
        used.add(f)
    L = length[nm]; q = nm.endswith("_qarm") or nm in deep; wmin = (8e6 if nm in deep else 5e5) / 1000
    for lab, fc, ec in (("TAR1", "#FF0000", "black"), ("TEL", "black", "none")):
        k = labs["subtelomeric"]; ids = {k[x] for x in (TEL if lab == "TEL" else {lab}) if x in k}
        bl = []  # intervals merged within 500 bp, blocks >= 500 bp (most k-mer hits are < 100 bp fragments)
        for s, e, i in sorted(x for x in iv["subtelomeric"][nm] if x[2] in ids):
            if bl and s - bl[-1][1] <= 500:
                bl[-1][1] = max(bl[-1][1], e)
            else:
                bl.append([s, e])
        v = [((L - e if q else s), max(e - s, wmin)) for s, e in bl if e - s >= 500]
        ax.broken_barh(v, (y - h / 2, h), facecolors=fc, edgecolor=ec, linewidth=0.4)
    ax.add_patch(plt.Rectangle((0, y - h / 2), L, h, fc="none", ec="black", lw=0.3))  # the sequence extent: outside it there is no sequence
    for s0, e0 in nruns[nm]:
        ax.add_patch(plt.Rectangle((L - e0 if q else s0, y - h / 2), e0 - s0, h, fc="white", ec="black", lw=0.3, hatch="/////"))
    if phr_bp:
        ax.plot([0, phr_bp], [y - 0.37, y - 0.37], color="black", lw=2.0, solid_capstyle="butt")
    for kind, x, v in marks:
        ax.plot(x, y + 0.44, marker="v" if "N" in kind else "D", ms=4 if "N" in kind else 3.2, color=VCOL[v], mec="black", mew=0.4)
    ax.add_patch(plt.Rectangle((-0.012, y - h / 2), 0.008, h, transform=ax.get_yaxis_transform(), clip_on=False,
                               fc=col["chromosome", own], ec="black", lw=0.3))
    ax.text(-0.016, y, label, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.5,
            **({"color": "#B2182B", "fontweight": "bold"} if nm not in deep and not phr_bp else {}))  # no called PHR: bold dark red
    return used


def short(nm):
    m = NAME.match(nm)
    return f"{m.group(1)} {m.group(4)[3:]}{m.group(5)[0]}" if m.group(4) else f"{m.group(1)} {DEEP_LAB[m.group(1)][3:]}"


chrkey = lambda nm: (lambda c: (int(c) if c.isdigit() else 23 + "XY".index(c)))(NAME.match(nm).group(4)[3:])
groups = [("wrong", "Flanks with a wrong join (reads stop in telomere at it, or no read on its telomere side)"),
          ("undecided", "Flanks with an unresolved join (no read spans it, nothing shows it is wrong)"),
          ("correct", "Flanks whose joins long reads span")]
def sig(nm):  # join signature of a flank, from the kinds of its candidate joins
    k = {j.split("@")[0] for j in tab[nm]["joins(kind@kb:len:class)"].split(";")}
    return "telN" if k & {"TEL+N", "N+TEL"} else "tel" if "TEL" in k else "n_" + tab[nm]["verdict"].replace("_tiny", "")
if a.by_signature:
    groups = [("telN", "Telomeric array next to an N run: beyond the telomere the scaffold carries a second copy of the same end"),
              ("tel", "Telomeric array inside the flank, no N run next to it"),
              ("n_wrong", "N run only, join wrong (reads stop in the telomere at it, or no read on its telomere side)"),
              ("n_undecided", "N run only, join unresolved (no read spans it)"),
              ("n_correct", "N run only, join spanned by long reads")]
pdf = PdfPages(f"{a.out}.pdf"); page = 0; anchor = {}
for g, title in groups + [("deep", "Two chimeras past 500 kb (8 Mb from the telomere)")]:
    if g == "deep":
        rows = sorted(deep); B = 4000; xmax = 8e6
    else:
        rows = sorted((nm for nm in tab if (sig(nm) == g if a.by_signature else tab[nm]["verdict"] in (g, g + "_tiny"))), key=lambda nm: (nm.endswith("_qarm"), chrkey(nm), nm)); B = 250; xmax = 5e5  # p arms first, then q arms
    npa = sum(not nm.endswith("_qarm") for nm in rows) if g != "deep" else len(rows)
    ys = [-(i * 1.0 + (1.0 if i >= npa else 0) + 1.0) for i in range(len(rows))]  # p block, gap, q block; room above for the block label
    W, rows_h, top, leg_h = 12.5, 0.2 * (-min(ys) + 0.8), 0.9, 1.0  # inches
    H = rows_h + top + leg_h + 0.45
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([2.3 / W, (leg_h + 0.45) / H, (W - 2.45) / W, rows_h / H])
    used = set()
    offs = []; flips = []; anchor[g] = []; phrs = []
    for i, nm in enumerate(rows):
        y = ys[i]; n0 = (len(ax.collections), len(ax.patches), len(ax.lines))
        if g == "deep":
            sq = deep[nm]; L = len(sq)
            marks = [("N", L - mm.end(), "end_at_join") for mm in re.finditer("N+", sq)]
            lab = f"{short(nm)}  {'T2T-scf' if nm.startswith('HG03521') else 'non-T2T'}"
            used |= draw(ax, nm, y, B, lab, DEEP_LAB[NAME.match(nm).group(1)][:-1], 0, marks)
        else:
            r = tab[nm]
            marks = [(j.split("@")[0], float(j.split("@")[1].split(":")[0]) * 1000, j.split(":")[-1]) for j in r["joins(kind@kb:len:class)"].split(";")]
            lv = {"contig": "T2T-ctg", "scaffold": "T2T-scf"}.get(r["hprc_t2t_level"], "non-T2T")
            tiny = " (<10kb)" if r["verdict"] == "wrong_tiny" else ""
            used |= draw(ax, nm, y, B, f"{short(nm)} {lv} PHR {int(r['paper_phr_bp']) // 1000}kb{tiny}", NAME.match(nm).group(4),
                         int(r["paper_phr_bp"]), marks)
            off = 0
            if a.align == "auto":
                L = length[nm]; q = nm.endswith("_qarm"); k = labs["subtelomeric"]; ids = {k[x] for x in TEL if x in k}; bl = []
                for s0, e0, i0 in sorted(x for x in iv["subtelomeric"][nm] if x[2] in ids):
                    if bl and s0 - bl[-1][1] <= 500: bl[-1][1] = max(bl[-1][1], e0)
                    else: bl.append([s0, e0])
                tl = [(L - e0 if q else s0) for s0, e0 in bl if e0 - s0 >= 500 and (L - e0 if q else s0) >= 2000]
                st = [(L - e0 if q else s0) for s0, e0 in nruns[nm]]
                if not tl and not st: raise SystemExit(f"FATAL: --align auto: no internal telomeric array and no N run in {nm}")
                use_tel = g in ("telN", "tel") or not a.by_signature
                if use_tel and not tl or not use_tel and not st: raise SystemExit(f"FATAL: --align auto: no {'internal telomeric array' if use_tel else 'N run'} in {nm}")
                off = min(tl) if use_tel else min(st); anchor[g].append("telomeric array" if use_tel else "N run")
            elif a.align == "n":
                L = length[nm]; q = nm.endswith("_qarm")
                st = [(L - e0 if q else s0) for s0, e0 in nruns[nm]]
                if not st: raise SystemExit(f"FATAL: --align n but no N run in {nm}")
                off = min(st)
            elif a.align == "join":
                bad = [x for _, x, v in marks if v != "spanned"]
                off = min(bad) if bad else min(x for _, x, _ in marks)
            flip = a.q_right and a.align != "none" and nm.endswith("_qarm")
            if off or flip:
                tr = mtransforms.Affine2D().translate(-off, 0).scale(-1 if flip else 1, 1) + ax.transData
                for art in ax.collections[n0[0]:] + ax.patches[n0[1]:] + ax.lines[n0[2]:]:
                    if (art.get_data_transform() if hasattr(art, "get_data_transform") else art.get_transform()) == ax.transData: art.set_transform(tr)
            offs.append(off); flips.append(flip); phrs.append((off, int(r["paper_phr_bp"]))); print(f"  {g}\t{nm}\toffset_bp\t{off}")
    if g != "deep" and a.align != "none":  # span of every row after the shift (and the mirror of q rows)
        sp = [((o - xmax, o) if f else (-o, xmax - o)) for o, f in zip(offs, flips)]
        lo, hi = min(x for x, _ in sp), max(y for _, y in sp)
    else:
        lo, hi = 0, xmax
    if a.zoom_kb and g != "deep":
        if a.align != "none": raise SystemExit("FATAL: --zoom-kb draws from the telomere, use it with --align none")
        lo, hi = 0, a.zoom_kb * 1e3; cut = [(y, pb) for y, (_, pb) in zip(ys, phrs) if pb > hi]
        for y, pb in cut: ax.annotate("", xy=(hi, y - 0.36), xytext=(hi - 0.03 * hi, y - 0.36), arrowprops=dict(arrowstyle="->", lw=0.8), annotation_clip=False)
        print(f"page {g}: zoom 0 to {a.zoom_kb:g} kb, {len(cut)} PHRs run past it")
    ax.set_xlim(lo, hi); ax.set_ylim(min(ys) - 0.6, 0.25); ax.set_yticks([])
    if g != "deep":
        if 0 < npa < len(rows): ax.axhline((ys[npa - 1] + ys[npa]) / 2, color="black", lw=0.8)
        for k0, t in ((0, f"p arms ({npa})"), (npa, f"q arms ({len(rows) - npa})")):
            if k0 < len(rows) and (k0 < npa if t.startswith("p") else True): ax.text(0.004, ys[k0] + 0.75, t, transform=ax.get_yaxis_transform(), fontsize=7.5, va="center", ha="left", fontweight="bold")
    ticks = np.arange(0, xmax + 1, xmax / 10) if (lo, hi) == (0, xmax) else (lambda st: np.arange(np.ceil(lo / st) * st, hi + 1, st))(next(x for x in (1e4, 2.5e4, 5e4, 1e5) if (hi - lo) / x <= 16))
    aligned = g != "deep" and a.align != "none"
    if aligned: ax.axvline(0, color="grey", lw=0.6, ls="--", zorder=0)
    ax.set_xticks(ticks); ax.set_xticklabels([f"{t / 1e6:g} Mb" if g == "deep" else f"{t / 1e3 + 0:g}" for t in ticks], fontsize=7)
    ax.tick_params(axis="x", top=True, labeltop=True)
    ax.set_xlabel("distance from the telomere" if g == "deep" else "distance from the telomere (kb)" if not aligned else
                  f"distance from the {'start of the first N run' if a.align == 'n' else 'first wrong or unresolved join' if a.align == 'join' else ' and '.join(sorted(set(anchor[g]))) + ' nearest the telomere'} (kb; telomere side " + ("negative for p ends, positive for q ends)" if a.q_right else "negative)"), fontsize=8)
    for s in ("left", "right"):
        ax.spines[s].set_visible(False)
    page += 1
    ax.set_title(f"{title}: {len(rows)}\nKaryoScope chromosome of origin, telomeric repeat black, TAR1 red, N runs hatched; square = the flank's own chromosome\nbold dark red name = no called PHR; (<10kb) = the piece beyond the wrong join is shorter than 10 kb", fontsize=9, loc="left")
    ck = lambda f: (int(f[3:]) if f[3:].isdigit() else 23 + "XY".index(f[3:])) if f.startswith("chr") else 99
    spec = sorted((f for f in used if f.startswith("chr")), key=ck)
    hs = [Patch(fc=col["chromosome", f], ec="black", lw=0.3, label=f) for f in spec]
    hs += [Patch(fc="#B0C4DE", ec="black", lw=0.3, label="shared by several chromosomes"), Patch(fc="#C8C8C8", ec="black", lw=0.3, label="novel (not in CHM13)"), Patch(fc="white", ec="black", lw=0.3, label="no KaryoScope label"),
           Patch(fc="black", ec="black", lw=0.3, label="telomeric repeat"), Patch(fc="#FF0000", ec="black", lw=0.4, label="TAR1")]
    hs += [Line2D([], [], marker="v", ls="", color=c, mec="black", label=t) for t, c in
           (("join spanned by reads", "#1a9850"), ("join wrong", "#d73027"), ("join unresolved", "#fdae61"))]
    hs += [Line2D([], [], marker="D", ls="", color="white", mec="black", label="telomeric array (triangle: N run)"),
           Patch(fc="white", ec="black", lw=0.3, hatch="/////", label="N run"),
           Line2D([], [], color="black", lw=2.0, label="called PHR (paper)")]
    fig.legend(handles=hs, loc="lower left", ncol=9, fontsize=6.5, frameon=False, bbox_to_anchor=(0.01, 0.005), handlelength=1.2, columnspacing=0.8)
    pdf.savefig(fig); fig.savefig(f"{a.out}.page{page}.png", dpi=110); plt.close(fig)
    print(f"page {page}: {g}, {len(rows)} rows, bin {B} bp" + (f", anchors {dict(collections.Counter(anchor[g]))}" if anchor.get(g) else ""))
pdf.close()
