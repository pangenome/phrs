#!/usr/bin/env python3
"""Source Data for Extended Data Fig. 3 (subtelomeric module maps), one sheet: ED3.

Reproduces the selection of paper_prep/figures/ed3_module_maps/figure_ed3_module_maps.R on its input
module_tiling.tsv (= scripts/cladistics/arm_module_tiling.final33.freq754.tsv): the 12 ends with the most
labelled 25 kb bins (ties in file order, as data.table's stable order), drawn top to bottom grouped by the end's own
community (then most bins, then name); adjacent bins with the same partner arm are one block, and every block carries
the partner's short name.
The caption statistics are recomputed from arm_module_orientation.final33.tsv, arm_module_order.final33.freq754.tsv
and arm_module_blocks.final33.freq754.tsv and printed for verification (they are not drawn).
Usage: python3 make_source_data_ed3.py [OUT_XLSX]
"""
import csv, os, sys, datetime, statistics as st, openpyxl
from scipy.stats import mannwhitneyu

R = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{R}/submission/source_data/Source_Data_ED3.xlsx"
TIL = f"{R}/paper_prep/figures/ed3_module_maps/module_tiling.tsv"
ORI, ORD, BLK = (f"{R}/scripts/cladistics/arm_module_{x}.tsv" for x in ("orientation.final33", "order.final33.freq754", "blocks.final33.freq754"))
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", flush=True)
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
log(f"inputs: {TIL}, {ORI}, {ORD}, {BLK}; output {OUT}")

t = rd(TIL)
nb = {}
for r in t:
    nb[r["arm"]] = nb.get(r["arm"], 0) + 1          # dict keeps first-appearance order
ex = sorted(nb, key=lambda a: -nb[a])[:12]           # stable sort = data.table order(-nbins)
own = {r["ChromArm"]: r["Community"] for r in rd(f"{R}/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")}
assert all(a in own for a in ex), [a for a in ex if a not in own]
ex.sort(key=lambda a: (int(own[a][1:]), -nb[a], a))  # figure: rows grouped by the end's own community, then most bins
log(f"tiling: {len(t)} bins on {len(nb)} ends; kept the 12 ends with most bins ({sum(nb[a] for a in ex)} bins), "
    f"dropped {len(nb) - 12} ends ({len(t) - sum(nb[a] for a in ex)} bins) with fewer bins, not drawn; rows {ex}")
short = lambda a: a.replace("chr", "").replace("_", "")
wb = openpyxl.Workbook(); ws = wb.active; ws.title = "ED3"
ws.append(["row_top_to_bottom", "chromosome_end", "own_community", "bin_index (25 kb bins, telomere at 0)", "bin_start_bp",
           "bin_end_bp", "top_partner_arm (most aligned bp)", "partner_community (fill colour)", "aligned_bp_from_partner (bp)",
           "block (adjacent bins with the same partner, drawn as one box)", "block_start_kb", "block_end_kb", "block_label_drawn"])
n = nblk = 0
for i, a in enumerate(ex, 1):
    rows = sorted((r for r in t if r["arm"] == a), key=lambda r: int(r["bin"]))
    runs, cur = [], []
    for r in rows:
        if cur and (r["partner_arm"] != cur[-1]["partner_arm"] or int(r["bin"]) != int(cur[-1]["bin"]) + 1):
            runs.append(cur); cur = []
        cur.append(r)
    runs.append(cur)
    for k, run in enumerate(runs, 1):
        nblk += 1
        for r in run:
            ws.append([i, a, own[a], int(r["bin"]), int(r["start"]), int(r["end"]), r["partner_arm"], r["partner_community"],
                       int(r["bp"]), k, int(run[0]["start"]) / 1e3, int(run[-1]["end"]) / 1e3, short(r["partner_arm"])]); n += 1
os.makedirs(os.path.dirname(OUT), exist_ok=True); wb.save(OUT)
log(f"wrote {OUT}: sheet ED3, {n} tiles in {nblk} blocks on 12 ends, every block labelled")

# verification against the caption
log(f"VERIFY tiled ends: {len(nb)} (caption 26 of 46)")
o = rd(ORI); S = sum(int(r["same_bp"]) for r in o); T = sum(int(r["total_bp"]) for r in o)
fr = [float(r["same_fraction"]) for r in o]
log(f"VERIFY orientation: {len(o)} arm pairs (caption 757), {T/1e9:.1f} Gbp (caption 9.5), same {100*S/T:.1f}% (caption 98.6%), "
    f"per-pair median {100*st.median(fr):.0f}% (caption 100%), pairs below 90% {sum(x < 0.9 for x in fr)} (caption 7)")
for tt, ks, cap in (("P-P", ("P-P",), 97.8), ("Q-Q", ("Q-Q",), 100.0), ("P-Q", ("P-Q", "Q-P"), 98.4)):
    d = [r for r in o if r["type"] in ks]
    log(f"VERIFY orientation {tt}: same {100*sum(int(r['same_bp']) for r in d)/sum(int(r['total_bp']) for r in d):.1f}% (caption {cap}%)")
od = rd(ORD); sj = [float(r["repertoire_jaccard"]) for r in od if r["community_relation"] == "same"]
dj = [float(r["repertoire_jaccard"]) for r in od if r["community_relation"] == "diff"]
log(f"VERIFY repertoire Jaccard: within {st.median(sj):.2f} (caption 0.81), between {st.median(dj):.2f} (caption 0.58), "
    f"one-sided Mann-Whitney p {mannwhitneyu(sj, dj, alternative='greater').pvalue:.1e} (caption 3e-8); pairs {len(sj)} within, {len(dj)} between")
b = rd(BLK)
log(f"VERIFY median block length: within {st.median(float(r['median_block']) for r in b if r['relation'] == 'same')/1e3:.1f} kb (caption 13.9), "
    f"between {st.median(float(r['median_block']) for r in b if r['relation'] == 'diff')/1e3:.1f} kb (caption 9.9)")
