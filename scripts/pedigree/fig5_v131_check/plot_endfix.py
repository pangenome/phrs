#!/usr/bin/env python3
"""16:9 image of the two v1.3.1-patch1 chromosome-end fixes: assembly before and after, with the person's reads on each.

usage: plot_endfix.py PACKAGE_DIR OUT_PNG   (PACKAGE_DIR = release_v1.3.1-patch1 with endfix_reads/ from endfix_reads_patch1.sbatch,
chain/, tables/)
Per fix: released window (upper bar) and patch1 window (lower bar) on the same kb scale, aligned blocks of the consensus chain as gray
bands, released bases removed in red, patch1 bases added in blue. Above the released bar the HiFi and ONT reads mapped to the released
diploid, below the patch1 bar the same reads mapped to the patch1 diploid: primary records only, packed in rows (at most MAXROWS
per stack, the rest counted), MAPQ 0 in light gray, a red cap at an end with >= 1 kb clipped (read bases that do not match there).
Side text: for the records aligned past the junction, their number, how many have MAPQ 0, their median identity (1 - NM / aligned
reference bp), and the records with >= 1 kb aligned on both sides of the junction; for end_replace the patch1 VCF records past the junction.
"""
import collections, csv, gzip, statistics, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
P, OUT = sys.argv[1:3]; MAXROWS, CLIP = 28, 1000
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#d9d8d4", "#fcfcfb"; BLUE, RED, GRAY, LIGHT, READ = "#2a78d6", "#c41e3a", "#c9c8c4", "#eceae6", "#3d3c39"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "text.color": INK, "figure.facecolor": SURF, "axes.facecolor": SURF})
ROLE = {"PAN011": "grandfather", "PAN027": "mother"}; ARM = {"end_replace": "q end", "tip_trim": "q end"}
def tsv(p): return list(csv.DictReader(open(p), delimiter="\t"))
def chain(f, c):
    bl, cur = [], False
    for l in open(f):
        x = l.split()
        if not x: continue
        if x[0] == "chain": cur = x[2] == c; t, q = int(x[5]), int(x[10]); continue
        if not cur: continue
        n = int(x[0]); bl.append((t, t + n, q, q + n))
        if len(x) == 3: t += n + int(x[1]); q += n + int(x[2])
    return bl
W = {r["fix"]: r for r in tsv(f"{P}/endfix_reads/windows.tsv")}; R = collections.defaultdict(list)
for r in tsv(f"{P}/endfix_reads/reads.tsv"):
    if int(r["flag"]) & 0x900: continue
    fx, t, a = r["label"].rsplit("_", 2); R[(fx, t, a)].append(r)
fig = plt.figure(figsize=(13.333, 7.5))
fig.text(0.04, 0.935, "The two chromosome-end fixes, before and after, with the person's reads", fontsize=22, weight="bold")
fig.text(0.04, 0.865, "Bars: v1.3.1 release (upper) and v1.3.1-patch1 (lower), same kb scale, gray bands join the same sequence, red = released bases removed, blue = bases added.\n"
         f"Lines: the person's HiFi and ONT reads (primary alignments) on the release (above) and on patch1 (below), gray = MAPQ 0, red cap = >= 1 kb of the read clipped.",
         fontsize=10.5, color=INK2, linespacing=1.45)
def pack(rows, x0):  # greedy rows by start; returns [(row, start_kb, end_kb, mapq, clip_left, clip_right)], hidden count
    out, ends, hid = [], [], 0
    for r in sorted(rows, key=lambda r: int(r["ref_start"])):
        s, e = int(r["ref_start"]), int(r["ref_end"]); i = next((k for k, v in enumerate(ends) if v + 300 < s), None)
        if i is None:
            if len(ends) == MAXROWS: hid += 1; continue
            ends.append(e); i = len(ends) - 1
        else: ends[i] = e
        out.append((i, (s - x0) / 1000, (e - x0) / 1000, int(r["mapq"]), int(r["clip_left"]) >= CLIP, int(r["clip_right"]) >= CLIP))
    return out, hid, len(ends)
def stack(ax, rows, x0, y0, h, down, lab, xmax):
    pk, hid, n = pack(rows, x0); dy = h / MAXROWS
    for i, a, b, mq, cl, cr in pk:
        y = y0 - (i + 0.5) * dy if down else y0 + (i + 0.5) * dy
        ax.plot([a, b], [y, y], color=READ if mq else GRAY, lw=0.9, solid_capstyle="butt")
        for x, f in ((a, cl), (b, cr)):
            if f: ax.plot([x, x], [y - dy * 0.45, y + dy * 0.45], color=RED, lw=1.4)
    ax.text(-0.6, y0 - h / 2 if down else y0 + h / 2, lab + (f"\n+{hid:,} not\ndrawn" if hid else ""), fontsize=9, color=INK2, ha="right", va="center", linespacing=1.2)
def stats(rows, J):
    cr = [r for r in rows if int(r["ref_start"]) <= J - 1000 and int(r["ref_end"]) >= J + 1000]; past = [r for r in rows if int(r["ref_end"]) > J]
    idn = [1 - int(r["nm"]) / (int(r["ref_end"]) - int(r["ref_start"])) for r in past if r["nm"] != "NA"]
    return len(past), sum(r["mapq"] == "0" for r in past), len(cr), (f"{100 * statistics.median(idn):.2f}%" if idn else "none")
def vcf_tail(sm, h, c, J):  # records of the patch1 VCF past the junction: count, substituted bp, inserted + deleted bp
    n = sb = ib = 0
    for l in gzip.open(f"{P}/vcf/{sm}.hap{h}.vcf.gz", "rt"):
        x = l.split("\t")
        if l[0] == "#" or x[0] != c or int(x[1]) < J: continue
        n += 1; d = len(x[4]) - len(x[3]); sb += len(x[3]) if d == 0 else 0; ib += abs(d)
    return n, sb, ib
for k, (fx, w) in enumerate(W.items()):
    sm, c = w["sample"], w["contig"]; rs, re_, fs, fe, JR, JC = (int(w[x]) for x in ("rel_start", "rel_end", "fin_start", "fin_end", "rel_junction", "fin_junction"))
    h = c.split("#")[1]; ch = [r for r in tsv(f"{P}/tables/v131p1.{sm}.changes.tsv") if r["contig"] == c and r["step"] == fx][0]
    X = max(re_ - rs, fe - fs) / 1000; ax = fig.add_axes([0.095, 0.455 - k * 0.425, 0.63, 0.385]); ax.set_xlim(-0.5, X + 0.5); ax.set_ylim(-4.3, 5.3); ax.axis("off")
    ax.add_patch(Rectangle((0, 0.85), (re_ - rs) / 1000, 0.3, fc=RED, ec="none")); ax.add_patch(Rectangle((0, -0.15), (fe - fs) / 1000, 0.3, fc=BLUE, ec="none"))
    for t0, t1, q0, q1 in chain(f"{P}/chain/{sm}.hap{h}.v1.3.1_to_patch1.chain", c):
        if t1 <= rs or t0 >= re_: continue
        a, b = (max(t0, rs) - rs) / 1000, (min(t1, re_) - rs) / 1000; x, y = (max(q0, fs) - fs) / 1000, (min(q1, fe) - fs) / 1000
        ax.add_patch(Rectangle((a, 0.85), b - a, 0.3, fc=LIGHT, ec="none")); ax.add_patch(Rectangle((x, -0.15), y - x, 0.3, fc=LIGHT, ec="none"))
        ax.add_patch(Polygon([(a, 0.85), (b, 0.85), (y, 0.15), (x, 0.15)], fc=GRID, ec="none", alpha=0.6))
    ax.text(-0.6, 1.0, "v1.3.1", fontsize=10, weight="bold", ha="right", va="center"); ax.text(-0.6, 0.0, "patch1", fontsize=10, weight="bold", ha="right", va="center")
    ax.plot([(JR - rs) / 1000] * 2, [1.2, 5.2], color=INK2, lw=0.6, ls=(0, (3, 3))); ax.plot([(JC - fs) / 1000] * 2, [-4.2, -0.2], color=INK2, lw=0.6, ls=(0, (3, 3)))
    stack(ax, R[(fx, "ont", "rel")], rs, 1.25, 1.9, False, "ONT", X); stack(ax, R[(fx, "hifi", "rel")], rs, 3.25, 1.9, False, "HiFi", X)
    stack(ax, R[(fx, "hifi", "fin")], fs, -0.25, 1.9, True, "HiFi", X); stack(ax, R[(fx, "ont", "fin")], fs, -2.25, 1.9, True, "ONT", X)
    for kb in range(0, int(X) + 1, 20): ax.text(kb, -4.45, f"{kb} kb", fontsize=8, color=INK2, ha="center", va="top")
    if fx == "end_replace":
        n, sb, ib = vcf_tail(sm, h, c, JR); what = [f"last {int(ch['orig_bp']) / 1000:.1f} kb replaced by {int(ch['final_bp']) / 1000:.1f} kb", f"(a HiFi-only hifiasm contig): {n} differences,", f"{sb:,} bp substituted, {ib:,} bp inserted or deleted"]
    else: what = [f"{int(ch['orig_bp']) / 1000:.1f} kb tail without telomeric repeats", "after the q telomere removed"]
    lines = [f"{sm} ({ROLE[sm]}) hap {h}\nchr{c.split('chr')[-1]} {ARM[fx]}"] + what + [f"error k-mers within 1 kb {int(ch['merqury_kmers_orig']):,} -> {int(ch['merqury_kmers_final']):,}", "",
             "reads at the junction (dashed), release -> patch1"]
    for t, lab in (("hifi", "HiFi"), ("ont", "ONT")):
        a, b = stats(R[(fx, t, "rel")], JR), stats(R[(fx, t, "fin")], JC)
        lines += [f"{lab} aligned past it: {a[0]:,} -> {b[0]:,}", f"  of them MAPQ 0: {a[1]:,} -> {b[1]:,}", f"  identity (median): {a[3]} -> {b[3]}",
                  f"  >= 1 kb on both sides: {a[2]:,} -> {b[2]:,}"]
    fig.text(0.745, 0.84 - k * 0.425, lines[0], fontsize=11.5, weight="bold", va="top", linespacing=1.3)
    fig.text(0.745, 0.775 - k * 0.425, "\n".join(lines[1:]), fontsize=9.5, color=INK2, va="top", linespacing=1.35)
fig.savefig(OUT, dpi=200, facecolor=SURF); print(f"wrote {OUT}", file=sys.stderr)
