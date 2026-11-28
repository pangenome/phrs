#!/usr/bin/env python3
"""All called PHRs at once: one 1-pixel row per telomere-anchored flank, x = distance from the telomere (0-500 kb, 5 kb windows).
usage: plot_all_phrs.py LEN_TSV PER_WINDOW_TSV READ_CHECK_TSV OUT_PDF
  LEN_TSV / PER_WINDOW_TSV: all-vs-all.1Mb.p95.id95.len{,.per_window}.tsv (paper call, 18,827 flanks).
  READ_CHECK_TSV: flank_joins_read_check.tsv; flanks with verdict wrong/wrong_tiny plus the three chimeras (HG03521#2 3q,
  HG02922#1 Xq, NA18982#1 18q) are the 28 excluded flanks (27 in this call, which already lacks NA18982#1 18q), marked with a red tick left of their row.
Color of a window: number of chromosomes (its own included) that share it, when the window passes the PHR test; light grey
when it was scanned and failed; white when the scan had stopped before it. Rows of an arm sorted by PHR length, longest on top.
Page 1: the 48 arms in a grid. Then one page per arm. Log: counts per arm, PHR total, check that every PHR starts at the telomere.
"""
import collections, csv, re, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import ListedColormap, BoundaryNorm
LEN, PW, RC, OUT = sys.argv[1:5]
ARM = re.compile(r"_(chr[0-9XY]+)_(parm|qarm)$")
def arm(n): m = ARM.search(n); return f"{m.group(1)}{m.group(2)[0]}"
phr = {}
for r in csv.DictReader(open(LEN), delimiter="\t"):
    phr[r["seq"]] = 0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])
print(f"{len(phr)} flanks, {sum(v > 0 for v in phr.values())} with a PHR", file=sys.stderr)
NB = 100; M = {n: np.zeros(NB, np.int16) for n in phr}; seen = collections.Counter(); drop = collections.Counter()
for r in csv.DictReader(open(PW), delimiter="\t"):
    if r["seq"] not in phr: drop[r["seq"]] += 1; continue  # flank not in the call (NA18982#1 18q, excluded in the paper)
    b = int(r["dist_from_telomere"]) // 5000
    if b >= NB: continue
    M[r["seq"]][b] = int(r["n_chrs"]) if r["passes_threshold"] == "True" else -1; seen[r["seq"]] += 1
print(f"windows of flanks not in the call: {dict(drop)}", file=sys.stderr)
miss = [n for n in phr if n not in seen]
if miss: sys.exit(f"ERROR {len(miss)} flanks without windows, e.g. {miss[:2]}")
bad = [n for n, L in phr.items() if L and M[n][0] <= 0]
print(f"PHRs whose first window does not pass: {len(bad)}", file=sys.stderr)
ex = {r["flank"] for r in csv.DictReader(open(RC), delimiter="\t") if r["verdict"] in ("wrong", "wrong_tiny")}
for pre, a in (("HG03521#2#", "chr3q"), ("HG02922#1#", "chrXq"), ("NA18982#1#", "chr18q")):
    h = [n for n in phr if n.startswith(pre) and arm(n) == a]
    if pre == "NA18982#1#" and not h: print("NA18982#1 chr18q: not in this call (excluded in the paper already)", file=sys.stderr); continue
    if len(h) != 1: sys.exit(f"ERROR chimera {pre}{a}: {len(h)} flanks")
    ex.add(h[0])
if len(ex) != 27 or not ex <= set(phr): sys.exit(f"ERROR excluded flanks in this call {len(ex)} (expected 27), not in the call {len(ex - set(phr))}")
order = [f"chr{c}{a}" for c in list(range(1, 23)) + ["X", "Y"] for a in "pq"]
by = collections.defaultdict(list)
for n in phr: by[arm(n)].append(n)
for a in by: by[a].sort(key=lambda n: (-phr[n], n))
cols = ["#FFFFFF", "#D9D9D9"] + [plt.get_cmap("viridis_r")(i / 22) for i in range(23)]  # 0 white, -1 grey, 1..23 chromosomes
cmap = ListedColormap(cols); norm = BoundaryNorm(np.arange(-1.5, 24.5), cmap.N)
code = lambda m: np.where(m == -1, 1, np.where(m == 0, 0, m + 1))  # data -> color index
img = lambda a: code(np.vstack([M[n] for n in by[a]])) if by.get(a) else np.zeros((1, NB))
def cb(fig, ax):
    sm = plt.cm.ScalarMappable(cmap=ListedColormap(cols[2:]), norm=BoundaryNorm(np.arange(0.5, 24.5), 23)); c = fig.colorbar(sm, ax=ax, fraction=0.02, pad=0.01)
    c.set_label("chromosomes sharing the window (own included); grey = scanned, failed; white = not scanned", fontsize=7); c.ax.tick_params(labelsize=6)
pdf = PdfPages(OUT)
fig, axs = plt.subplots(8, 6, figsize=(13, 17), gridspec_kw=dict(hspace=0.45, wspace=0.25, left=0.04, right=0.93, top=0.95, bottom=0.03))
for ax, a in zip(axs.flat, order):
    ax.imshow(img(a), aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=24, extent=(0, 500, len(by[a]), 0))
    ne = sum(n in ex for n in by[a])
    ax.set_title(f"{a}: {sum(phr[n] > 0 for n in by[a])} PHR / {len(by[a])}" + (f", {ne} excl." if ne else ""), fontsize=7)
    ax.set_xticks([0, 250, 500]); ax.tick_params(labelsize=5.5); ax.set_yticks([])
    for i, n in enumerate(by[a]):
        if n in ex: ax.plot(-6, i + 0.5, marker=">", color="red", ms=3, clip_on=False)
fig.suptitle(f"All {len(phr):,} flanks, {sum(v > 0 for v in phr.values()):,} PHRs (rows = haplotype flanks sorted by PHR length; x = kb from the telomere; red > = the 27 further excluded flanks)", fontsize=9)
cb(fig, list(axs.flat)); pdf.savefig(fig); plt.close(fig)
for a in order:
    k = len(by[a]); fig, ax = plt.subplots(figsize=(11, 8.5)); fig.subplots_adjust(left=0.05, right=0.9, top=0.92, bottom=0.07)
    ax.imshow(img(a), aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=24, extent=(0, 500, k, 0))
    for i, n in enumerate(by[a]):
        if n in ex: ax.plot(-4, i + 0.5, marker=">", color="red", ms=4, clip_on=False); ax.text(502, i + 0.5, n.split(":")[0], fontsize=5, va="center", color="red")
    ax.set_xlabel("distance from the telomere (kb)", fontsize=8); ax.set_ylabel(f"{k} haplotype flanks, longest PHR on top", fontsize=8); ax.tick_params(labelsize=7)
    ax.set_title(f"{a}: {sum(phr[n] > 0 for n in by[a])} PHRs in {k} flanks, median PHR {np.median([phr[n] for n in by[a]]) / 1e3:.0f} kb", fontsize=9)
    cb(fig, ax); pdf.savefig(fig); plt.close(fig)
    print(f"{a}\tflanks {k}\tPHR {sum(phr[n] > 0 for n in by[a])}\texcluded {sum(n in ex for n in by[a])}", file=sys.stderr)
pdf.close(); print(f"wrote {OUT}: 1 + {len(order)} pages", file=sys.stderr)
# Second PDF (OUT with .by_chromosome.pdf): per chromosome two panels, p arm left (telomere at the left edge) and q arm right
# (telomere at the right edge); one row per contig (SAMPLE#HAP#CONTIG), so a contig that spans both arms has its two ends on the
# same row and a contig that ends inside the chromosome leaves the other side empty. Rows sorted by p PHR, then q PHR length.
OUT2 = OUT[:-4] + ".by_chromosome.pdf"; pdf = PdfPages(OUT2); chroms = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]
def contig(n): return n.split(":")[0]
for page in range(0, 24, 4):
    fig, axs = plt.subplots(4, 2, figsize=(11, 17), gridspec_kw=dict(hspace=0.25, wspace=0.03, left=0.07, right=0.9, top=0.95, bottom=0.03))
    for row, c in zip(axs, chroms[page:page + 4]):
        P = {contig(n): n for n in by[c + "p"]}; Q = {contig(n): n for n in by[c + "q"]}
        keys = sorted(set(P) | set(Q), key=lambda k: (-phr.get(P.get(k), 0), -phr.get(Q.get(k), 0), k))
        both = sum(k in P and k in Q for k in keys)
        for ax, side, D in ((row[0], "p", P), (row[1], "q", Q)):
            im = code(np.vstack([M[D[k]] if k in D else np.zeros(NB, np.int16) for k in keys]))
            ax.imshow(im, aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=24, extent=(0, 500, len(keys), 0))  # x = kb from the telomere
            for i, k in enumerate(keys):
                if k in D and D[k] in ex: ax.plot(-8 if side == "p" else -8, i + 0.5, marker=">" if side == "p" else "<", color="red", ms=3, clip_on=False)
            ax.set_yticks([]); ax.tick_params(labelsize=6)
            if side == "q": ax.set_xlim(510, -10)  # q telomere at the right edge
            else: ax.set_xlim(-10, 510)
            ax.set_title(f"{c}{side}: {sum(phr[D[k]] > 0 for k in D)} PHRs in {len(D)} flanks", fontsize=8)
            ax.set_xlabel(f"kb from the {side} telomere", fontsize=6.5)
        row[0].set_ylabel(f"{c}: {len(keys)} contigs, {both} with both ends", fontsize=7)
        print(f"{c}\tcontigs {len(keys)}\tboth ends {both}\tp only {sum(k in P and k not in Q for k in keys)}\tq only {sum(k in Q and k not in P for k in keys)}", file=sys.stderr)
    for ax in axs.flat[len(chroms[page:page + 4]) * 2:]: ax.axis("off")
    fig.suptitle("One row per contig: p end left (telomere at the left edge), q end right (telomere at the right edge); red = excluded flank", fontsize=9)
    cb(fig, list(axs.flat)); pdf.savefig(fig); plt.close(fig)
pdf.close(); print(f"wrote {OUT2}: 6 pages", file=sys.stderr)
