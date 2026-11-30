#!/usr/bin/env python3
"""One page per candidate break: dot plot of the first 550 kb (telomere first) of the flank against the first 550 kb of the CHM13 flank of the same arm,
KaryoScope chromosome track, N runs, ONT and HiFi breaks and the paper PHR, and the numbers that classified the break.
usage: plot_break_candidates.py DIR OUT_PDF   DIR holds breaks_within500kb.tsv break_side_class.tsv break_sides.tsv break_sides5k.tsv ks5mb_bins.tsv ks_colors.tsv ont_all.tsv hifi_all.tsv
and break_cand10_align/<arm>.paf (break_loci_align.py output for the candidates, queries named cand|break|sample#hap#contig)."""
import sys, csv, re, collections
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
D, OUT = sys.argv[1:3]; W = 550000
rd = lambda p: list(csv.DictReader(open(f"{D}/{p}"), delimiter="\t"))
br = {r["flank"]: r for r in rd("breaks_within500kb.tsv")}; cls = {r["flank"]: r["class"] for r in rd("break_side_class.tsv")}
cand = [f for f in br if br[f]["in112"] == "new" and not cls[f].startswith("own>own collinear")]
sd = {k: collections.defaultdict(dict) for k in ("30", "5")}
for k, p in (("30", "break_sides.tsv"), ("5", "break_sides5k.tsv")):
    for r in rd(p): sd[k][r["flank"]][r["side"]] = r
col = {r["feature"]: r["color"] for r in rd("ks_colors.tsv") if r["feature_set"] == "chromosome"}; col["novel"] = "#C8C8C8"; col["unannotated"] = "#FFFFFF"
bins = collections.defaultdict(list)
for r in rd("ks5mb_bins.tsv"): bins[r["flank"]].append((r["kind"], int(r["start"]), int(r["len"]), r["label"]))
K = "breaks(dist_from_telomere:len:cov_telomere_side/cov_far_side)"
def brk(p): return {r["flank"]: ([] if r[K] == "." else [(int(x.split(":")[0]), int(x.split(":")[1])) for x in r[K].split(",")]) for r in rd(p)}
O, H = brk("ont_all.tsv"), brk("hifi_all.tsv")
NAME = re.compile(r"^([^#]+#[^#]+)#([^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$"); arm = lambda n: (lambda m: m.group(5)[3:] + m.group(6)[0])(NAME.match(n))
pdf = PdfPages(OUT)
for f in cand:
    a = arm(f); m = NAME.match(f); key = f"cand|break|{m.group(1)}#{m.group(2)}"; r = br[f]; s0, ln = int(r["start"]), int(r["len"])
    seg = []
    for l in open(f"{D}/break_cand10_align/{a}.paf"):
        x = l.split("\t")
        if x[0] == key and int(x[10]) >= 1000 and int(x[11]) >= 5: seg.append((int(x[2]), int(x[3]), int(x[7]), int(x[8]), x[4], int(x[9]) / int(x[10])))
    fig = plt.figure(figsize=(11, 8.5)); ax = fig.add_axes([0.07, 0.40, 0.55, 0.50]); tr = fig.add_axes([0.07, 0.12, 0.55, 0.20], sharex=ax)
    for qs, qe, ts, te, st, idn in seg:
        ax.plot([qs / 1e3, qe / 1e3], [ts / 1e3, te / 1e3] if st == "+" else [te / 1e3, ts / 1e3], color="#2166ac" if st == "+" else "#b2182b", lw=1.6)
    ax.axvspan(s0 / 1e3, (s0 + ln) / 1e3, color="gray", alpha=0.3); ax.set_ylabel(f"CHM13 {a} end (kb from the telomere)", fontsize=8); ax.set_xlim(0, W / 1e3); ax.set_ylim(0, W / 1e3)
    ax.set_title(f"{f.split(':')[0]} {a}: alignment of the first 550 kb to CHM13 (blue +, red -, gray = ONT break)", fontsize=8); ax.tick_params(labelsize=7); plt.setp(ax.get_xticklabels(), visible=False)
    for k, s, n, lab in bins[f]:
        if k == "chr" and s < W: tr.broken_barh([(s / 1e3, min(n, W - s) / 1e3)], (0.55, 0.3), facecolors=col.get(lab, "#999999"), edgecolor="none")
        if k == "N": tr.add_patch(plt.Rectangle((s / 1e3, 0.55), n / 1e3, 0.3, fc="white", ec="black", lw=0.4, hatch="/////"))
        if k in ("TEL", "TAR1"): tr.broken_barh([(s / 1e3, max(n, 500) / 1e3)], (0.55, 0.3), facecolors="black" if k == "TEL" else "red", edgecolor="none")
    for b in O.get(f, []): tr.add_patch(plt.Rectangle((b[0] / 1e3, 0.9), max(b[1], 1000) / 1e3, 0.07, fc="#d73027", ec="none"))
    for b in H.get(f, []): tr.add_patch(plt.Rectangle((b[0] / 1e3, 0.35), max(b[1], 1000) / 1e3, 0.07, fc="#4575b4", ec="none"))
    p = int(r["phr"]); tr.plot([0, min(p, W) / 1e3], [0.2, 0.2], color="black", lw=3, solid_capstyle="butt")
    tr.axvline(500, color="black", ls="--", lw=0.5); tr.set_ylim(0, 1.05); tr.set_yticks([0.2, 0.7]); tr.set_yticklabels(["PHR", "KaryoScope"], fontsize=7); tr.set_xlabel("distance from the telomere (kb)", fontsize=8); tr.tick_params(labelsize=7)
    A, B = sd["30"][f]["A"], sd["30"][f]["B"]; A5, B5 = sd["5"][f]["A"], sd["5"][f]["B"]
    txt = [f"flank: {f}", f"class: {cls[f]}", "", f"ONT break: starts {s0:,} bp from the telomere, length {ln:,} bp", f"coverage at the break edges (telomere/far side): {r['cov_tel']}/{r['cov_far']}", f"HiFi break overlapping: {r['hifi_ovl']}",
           f"N inside the break +-2 kb: {r['N_bp']} bp, telomere {r['TEL_bp']} bp, TAR1 {r['TAR1_bp']} bp", f"KaryoScope label 20 kb before/after: {r['lab_before']} / {r['lab_after']}", f"paper PHR: {int(r['phr']):,} bp, crosses the break start: {r['phr_crosses']}", "",
           "sides mapped to the 48 CHM13 ends (identity >= 0.9):", f"  30 kb before: own arm {A['own_bp']} of {A['nonN_bp']} bp non-N, other arm {A['other_best_arm'] or '-'} {A['other_best_bp']}", f"  30 kb after:  own arm {B['own_bp']} of {B['nonN_bp']} bp non-N, other arm {B['other_best_arm'] or '-'} {B['other_best_bp']}",
           f"   5 kb before: own arm {A5['own_bp']} of {A5['nonN_bp']}, other {A5['other_best_arm'] or '-'} {A5['other_best_bp']}", f"   5 kb after:  own arm {B5['own_bp']} of {B5['nonN_bp']}, other {B5['other_best_arm'] or '-'} {B5['other_best_bp']}",
           "", f"alignment blocks >= 1 kb to CHM13: {len(seg)}"]
    fig.text(0.65, 0.90, "\n".join(txt), fontsize=7.2, va="top", family="monospace", wrap=True)
    pdf.savefig(fig); plt.close(fig)
pdf.close(); print(f"wrote {OUT}: {len(cand)} pages", file=sys.stderr)
