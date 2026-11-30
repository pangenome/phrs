#!/usr/bin/env python3
"""Flanks (5 Mb, telomere on the left) with a read-span break, over the KaryoScope chromosome of origin.
usage: plot_span_breaks.py --bins ks_bins.tsv --colors colors.tsv --ont ont_all.tsv [--hifi hifi_all.tsv] --phr LEN_TSV --check READ_CHECK_TSV --out PREFIX [--xmax-kb 5000]
One row per flank. Track = KaryoScope HKS_human_CHM13_v2 chromosome label (smoothed, 5 kb bins, KaryoScope colors; labels shared by several
chromosomes in light blue), telomere blocks black, TAR1 red with black edge, N runs hatched. Above the track: red bar = ONT break (no read spans it with
>= 5 kb on both sides), blue bar = HiFi break. Below: black bar = paper PHR (500 kb call), dashed vertical line = 500 kb. Name in bold dark red = no PHR called;
right of the row: ONT/HiFi break lengths and the verdict if the flank is among the 112 checked with reads. Pages by group, rows sorted by the start of the first break:
  both  = a break within 500 kb seen by ONT and by HiFi (overlapping)
  ont   = a break within 500 kb seen by ONT only
  hifi  = ONT breaks only beyond 500 kb, a HiFi break within 500 kb
  far   = breaks only beyond 500 kb"""
import argparse, collections, csv, re, sys, textwrap
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
ap = argparse.ArgumentParser(description=__doc__)
for k in ("bins", "colors", "ont", "phr", "check", "out"): ap.add_argument(f"--{k}", required=True)
ap.add_argument("--hifi"); ap.add_argument("--xmax-kb", type=float, default=5000); ap.add_argument("--rows", type=int, default=40)
a = ap.parse_args()
NAME = re.compile(r"^([^#]+#[^#]+)#([^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$")
key = lambda n: (lambda m: (m.group(2), m.group(5), m.group(6)))(NAME.match(n))
K = "breaks(dist_from_telomere:len:cov_telomere_side/cov_far_side)"
def breaks(path):
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        out[r["flank"]] = [] if r[K] == "." else [(int(x.split(":")[0]), int(x.split(":")[1])) for x in r[K].split(",")]
    return out
ont = breaks(a.ont); hifi = breaks(a.hifi) if a.hifi else {}
col = {}
for r in csv.DictReader(open(a.colors), delimiter="\t"):
    if r["feature_set"] == "chromosome": col[r["feature"]] = r["color"]
col["novel"] = "#C8C8C8"; col["unannotated"] = "#FFFFFF"
bins = collections.defaultdict(list)
for r in csv.DictReader(open(a.bins), delimiter="\t"): bins[r["flank"]].append((r["kind"], int(r["start"]), int(r["len"]), r["label"], int(r["length"])))
flanks = sorted(bins); print(f"{len(flanks)} flanks in {a.bins}", file=sys.stderr)
phr = {}
for r in csv.DictReader(open(a.phr), delimiter="\t"): phr[key(r["seq"])] = 0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])
chk = {key(r["flank"]): r["verdict"] for r in csv.DictReader(open(a.check), delimiter="\t")}
ov = lambda x, y: x[0] < y[0] + y[1] and y[0] < x[0] + x[1]
def group(nm):
    o = [b for b in ont.get(nm, []) if b[0] < 500000]; h = [b for b in hifi.get(nm, []) if b[0] < 500000]
    if any(ov(x, y) for x in o for y in h): return "both"
    if o: return "ont"
    if h: return "hifi"
    return "far"
G = [("both", "Break within 500 kb seen by ONT and HiFi"), ("ont", "Break within 500 kb seen by ONT only"),
     ("hifi", "ONT break only beyond 500 kb, HiFi break within 500 kb"), ("far", "Breaks only beyond 500 kb")]
first = lambda nm: min([b[0] for b in ont.get(nm, []) + hifi.get(nm, [])] or [10**9])
rows = collections.defaultdict(list)
for nm in flanks: rows[group(nm)].append(nm)
for g, t in G: print(f"{g}: {len(rows[g])} flanks ({t})", file=sys.stderr)
used = set(); pdf = PdfPages(f"{a.out}.pdf"); xmax = a.xmax_kb * 1000
def page(g, title, chunk, pno, npg):
    H = 0.2 * len(chunk) + 2.0; fig = plt.figure(figsize=(12.5, H)); ax = fig.add_axes([2.2 / 12.5, 1.1 / H, 7.3 / 12.5, (H - 2.0) / H])
    for i, nm in enumerate(chunk):
        y = -i * 1.4; L = bins[nm][0][4]; h = 0.6
        for kind, s, n, lab, _ in bins[nm]:
            if kind == "chr":
                ax.broken_barh([(s, n)], (y - h / 2, h), facecolors=col.get(lab, "#999999"), edgecolor="none"); used.add(lab)
        for kind, s, n, lab, _ in bins[nm]:
            if kind == "TEL": ax.broken_barh([(s, max(n, xmax / 1000))], (y - h / 2, h), facecolors="black", edgecolor="none")
            if kind == "TAR1": ax.broken_barh([(s, max(n, xmax / 1000))], (y - h / 2, h), facecolors="#FF0000", edgecolor="black", linewidth=0.3)
            if kind == "N": ax.add_patch(plt.Rectangle((s, y - h / 2), n, h, fc="white", ec="black", lw=0.3, hatch="/////"))
        ax.add_patch(plt.Rectangle((0, y - h / 2), L, h, fc="none", ec="black", lw=0.3))
        for b in ont.get(nm, []): ax.add_patch(plt.Rectangle((b[0], y + 0.32), max(b[1], xmax / 600), 0.2, fc="#d73027", ec="none"))
        for b in hifi.get(nm, []): ax.add_patch(plt.Rectangle((b[0], y + 0.54), max(b[1], xmax / 600), 0.2, fc="#4575b4", ec="none"))
        p = phr.get(key(nm), 0)
        if p: ax.plot([0, p], [y - 0.4, y - 0.4], color="black", lw=2.0, solid_capstyle="butt")
        m = NAME.match(nm); lab = f"{m.group(1)} {m.group(5)[3:]}{m.group(6)[0]}"
        ax.text(-0.01, y, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6, **({} if p else {"color": "#B2182B", "fontweight": "bold"}))
        f = lambda B: "/".join(f"{b[1] / 1000:.0f}@{b[0] / 1000:.0f}" for b in B[:3]) + ("+" if len(B) > 3 else "")
        v = chk.get(key(nm)); txt = f"ONT {f(ont.get(nm, []))}" + (f"  HiFi {f(hifi[nm])}" if nm in hifi else "") + (f"  [{v}]" if v else "")
        ax.text(1.01, y, txt, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=5)
    ax.axvline(500000, color="black", lw=0.6, ls="--"); ax.set_xlim(0, xmax); ax.set_ylim(-(len(chunk) - 1) * 1.4 - 0.9, 0.9)
    ax.set_yticks([]); ax.set_xlabel("distance from the telomere (kb)", fontsize=7); ax.tick_params(labelsize=6)
    ax.set_xticks([x for x in range(0, int(xmax) + 1, int(xmax / 5))]); ax.set_xticklabels([f"{x // 1000}" for x in ax.get_xticks()])
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    fig.text(0.01, 1 - 0.2 / H, f"{title}: {len(rows[g])} flanks, page {pno} of {npg}\n" + "\n".join(textwrap.wrap("Red bar above = ONT break, blue = HiFi break, black bar below = paper PHR, dashed = 500 kb, "
             "hatched = N run, black = telomere, red = TAR1. Right label: ONT and HiFi breaks as length@start in kb (first 3), [verdict] if the flank is among the 112 read-checked flanks.", 190)), fontsize=6.5, va="top")
    leg = [Patch(fc=col.get(l, "#999999"), ec="black", lw=0.3, label=l) for l in sorted(used, key=lambda x: (x.startswith("chr") is False, len(x), x))[:40]]
    fig.legend(handles=leg, loc="lower center", ncol=14, fontsize=5, frameon=False, bbox_to_anchor=(0.5, 0.0))
    pdf.savefig(fig); plt.close(fig)
for g, t in G:
    rs = sorted(rows[g], key=lambda nm: (first(nm), nm)); n = max(1, -(-len(rs) // a.rows))
    for i in range(0, len(rs), a.rows): page(g, t, rs[i:i + a.rows], i // a.rows + 1, n)
pdf.close(); print(f"wrote {a.out}.pdf", file=sys.stderr)
