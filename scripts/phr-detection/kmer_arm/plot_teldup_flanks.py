#!/usr/bin/env python3
"""Flanks with the telomere-anchored duplication (and controls), 0-500 kb from the telomere, 4 flanks per page. Per flank three panels:
KaryoScope (chromosome label per 1 kb bin, telomere black, TAR1 red, N hatched), paper PHR (black bar under it), k-mer duplication (5 kb windows with a same-flank copy >= 25 kb away in grey,
windows on the telomere-anchored diagonal in purple, purple arrow = the first 15 kb is copied at that distance); ONT and HiFi panels: mean depth (grey), reads spanning the bin with
>= 5 kb on both sides (blue; 0 = no read joins the two sides), alignment ends with a clip >= 500 bp (red bars, right axis).
usage: plot_teldup_flanks.py DIR OUT_PDF   DIR holds pdf_flanks.tsv pdf_flanks.bins.tsv pdf_profile_ont.tsv pdf_profile_hifi.tsv teldup.k500.tsv all_self.k500.tsv.gz ks_colors.tsv
paper PHR call and read-check table read from the repo (data/all-vs-all.1Mb.p95.id95.len.tsv, scripts/phr-detection/flank_joins_read_check.tsv)."""
import sys, csv, gzip, re, collections
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
D, OUT = sys.argv[1:3]; R = "/home/guarracino/git/phrs"
rd = lambda p: csv.DictReader(open(p), delimiter="\t")
grp = {r["flank"]: r["group"] for r in rd(f"{D}/pdf_flanks.tsv")}
TITLE = {"A_undecided_flagged": "A. Undecided joins with the telomere-anchored copy (candidates to exclude)", "B_excluded_flagged": "B. The excluded flanks that the k-mer signature finds",
         "C_other_flagged": "C. Other flanks with the signature (reads span them: real duplications)", "D_correct_control": "D. Controls: joins that long reads span"}
col = {r["feature"]: r["color"] for r in rd(f"{D}/ks_colors.tsv") if r["feature_set"] == "chromosome"}; col["novel"] = "#C8C8C8"; col["unannotated"] = "#FFFFFF"
bins = collections.defaultdict(list)
for r in rd(f"{D}/pdf_flanks.bins.tsv"): bins[r["flank"]].append((r["kind"], int(r["start"]), int(r["len"]), r["label"]))
prof = collections.defaultdict(lambda: collections.defaultdict(list))
for p in ("ont", "hifi"):
    for r in rd(f"{D}/pdf_profile_{p}.tsv"): prof[r["flank"]][p].append((int(r["bin_kb"]) + 0.5, float(r["cov"]), int(r["span"]), int(r["clips"])))
td = {r["flank"]: r for r in rd(f"{D}/teldup.k500.tsv")}
P = re.compile(r"^(.+)\|(\d+)\|\d+$"); dup = collections.defaultdict(dict)
for r in csv.DictReader(gzip.open(f"{D}/all_self.k500.tsv.gz", "rt"), delimiter="\t"):
    f, i = P.match(r["window"]).groups()
    if f in grp and r["dup_best"] != "NA": dup[f][int(i)] = int(r["dup_idx"]) - int(i)
phr = {r["seq"]: (0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])) for r in rd(f"{R}/data/all-vs-all.1Mb.p95.id95.len.tsv")}
rc = {r["flank"]: r for r in rd(f"{R}/scripts/phr-detection/flank_joins_read_check.tsv")}
pdf = PdfPages(OUT); order = sorted(grp, key=lambda f: (grp[f], f))
for g in sorted(TITLE):
    fl = [f for f in order if grp[f] == g]
    for k in range(0, len(fl), 4):
        fig = plt.figure(figsize=(11, 15)); fig.suptitle(f"{TITLE[g]} ({len(fl)} flanks), page {k // 4 + 1}", fontsize=10, y=0.995)
        for j, f in enumerate(fl[k:k + 4]):
            top = 0.97 - j * 0.24; ax = fig.add_axes([0.08, top - 0.07, 0.84, 0.05]); ao = fig.add_axes([0.08, top - 0.135, 0.84, 0.055], sharex=ax); ah = fig.add_axes([0.08, top - 0.20, 0.84, 0.055], sharex=ax)
            for kind, s, n, lab in bins[f]:
                if kind == "chr": ax.broken_barh([(s / 1e3, n / 1e3)], (0.45, 0.4), facecolors=col.get(lab, "#999999"), edgecolor="none")
            for kind, s, n, lab in bins[f]:
                if kind == "TEL": ax.broken_barh([(s / 1e3, max(n, 800) / 1e3)], (0.45, 0.4), facecolors="black", edgecolor="none")
                if kind == "TAR1": ax.broken_barh([(s / 1e3, max(n, 800) / 1e3)], (0.45, 0.4), facecolors="red", edgecolor="black", linewidth=0.3)
                if kind == "N": ax.add_patch(plt.Rectangle((s / 1e3, 0.45), max(n, 300) / 1e3, 0.4, fc="white", ec="black", lw=0.5, hatch="/////"))
            p = phr.get(f, 0); ax.plot([0, p / 1e3], [0.3, 0.3], color="black", lw=3, solid_capstyle="butt")
            off = td[f]["offset_kb"]; o5 = float(off) / 5 if off else None
            for i, d in dup[f].items():
                on = o5 is not None and abs(d - o5) <= 2; ax.broken_barh([(i * 5, 5)], (0.92, 0.08), facecolors="#7b3294" if on else "#aaaaaa", edgecolor="none")
            if off: ax.annotate("", xy=(float(off), 1.08), xytext=(0, 1.08), arrowprops=dict(arrowstyle="->", color="#7b3294", lw=1.2), annotation_clip=False)
            ax.set_ylim(0, 1.15); ax.set_yticks([0.3, 0.65, 0.96]); ax.set_yticklabels(["PHR", "KaryoScope", "k-mer copy"], fontsize=6); plt.setp(ax.get_xticklabels(), visible=False)
            v = rc.get(f); info = f"read check: {v['verdict']}, joins {v['joins(kind@kb:len:class)'][:80]}" if v else "not among the 112 read-checked flanks"
            ax.set_title(f"{f}   PHR {p / 1e3:.0f} kb   k-mer copy of the first 15 kb at {off or '-'} kb\n{info}", fontsize=7, loc="left")
            for a, pl in ((ao, "ont"), (ah, "hifi")):
                x = prof[f][pl]
                if not x: a.text(0.5, 0.5, f"no {pl.upper()} alignments in the HPRC bucket for this sample", transform=a.transAxes, ha="center", fontsize=7); a.set_yticks([]); continue
                a.fill_between([t[0] for t in x], [t[1] for t in x], color="#cccccc", lw=0, step="mid"); a.plot([t[0] for t in x], [t[2] for t in x], color="#2166ac", lw=0.8, drawstyle="steps-mid")
                a.set_ylabel(pl.upper(), fontsize=7); a.tick_params(labelsize=6); a2 = a.twinx(); a2.bar([t[0] for t in x], [t[3] for t in x], width=1, color="#d73027"); a2.tick_params(labelsize=5, colors="#d73027")
                if pl == "ont": plt.setp(a.get_xticklabels(), visible=False)
            ah.set_xlim(0, 500); ah.set_xlabel("distance from the telomere (kb)   grey = depth, blue = reads spanning with 5 kb each side, red = clipped read ends (right axis)", fontsize=6.5)
        pdf.savefig(fig); plt.close(fig)
pdf.close(); print(f"wrote {OUT}", file=sys.stderr)
