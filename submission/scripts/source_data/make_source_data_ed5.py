#!/usr/bin/env python3
"""Source Data for Extended Data Fig. 5 (divergence ratio against distance from the telomere): sheets ED5a, ED5b,
ED5c and ED5c_box, after the three drawn panels a-c of the figure (the caption has no panel letters).

Repeats paper_prep/figures/ed6_telomere_profile/figure_ed6_telomere_profile.py on the same inputs:
  --json  scripts/ci/telomere_end_ratio_curves.py on the final set (job 2985171,
          /moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/telomere_end_curves.json)
  --k15   arm-level Leiden assignments, 754-seed partition
Ratio = paralogous / allelic divergence in a 2 kb distance bin; bins starting below 6 kb (TERRA array) are not drawn.
ED5b holds the 350 end curves the figure draws (random.seed(3) sample, as the script) and the community medians,
which use all usable ends.
Usage: python3 make_source_data_ed5.py [--json J] [--k15 K] [--out XLSX]
"""
import argparse, json, os, random, datetime, statistics as st, openpyxl
from matplotlib.cbook import boxplot_stats

R = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
ap = argparse.ArgumentParser()
ap.add_argument("--json", default="/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns/final/divergence/telomere_end_curves.json")
ap.add_argument("--k15", default=f"{R}/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.freq754.tsv")
ap.add_argument("--out", default=f"{R}/submission/source_data/Source_Data_ED5.xlsx")
a = ap.parse_args()
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", flush=True)
log(f"inputs: {a.json}, {a.k15}; output {a.out}")
MASK = 6.0
TIERS = ["C7", "C15", "C14", "C3", "C8", "C11", "C1"]          # panel b legend order
d = json.load(open(a.json)); comm = {l.split("\t")[0]: l.split("\t")[1] for l in open(a.k15).read().splitlines()[1:]}
arms, ends = d["arms"], d["ends"]
log(f"json: {len(arms)} arms, {len(ends)} ends; communities for {len(comm)} arms")
wb = openpyxl.Workbook(); wb.remove(wb.active)
HB = ["bin_from_kb", "bin_to_kb", "bin_mid_kb (x)", "paralog / allelic divergence ratio (y)"]


def sheet(name, header, rows):
    ws = wb.create_sheet(name); ws.append(header)
    for r in rows:
        ws.append(list(r))
    log(f"sheet {name}: {len(rows)} rows")


def medcurve(rowsets, nmin):
    out = []
    for lo, hi in bins:
        v = [x["ratio"] for rs in rowsets for x in rs if x.get("ratio") and x["from_kb"] == lo]
        if len(v) >= nmin:
            out.append((lo, hi, (lo + hi) / 2, st.median(v), len(v)))
    return out


# a: per-arm curves (>= 5 usable bins) and cohort median over arms (>= 10 values per bin)
A, kept = [], 0
for arm, rows in arms.items():
    r = [x for x in rows if x.get("ratio") and x["from_kb"] >= MASK]
    if len(r) < 5:
        continue
    kept += 1; A += [("arm", arm, x["from_kb"], x["to_kb"], (x["from_kb"] + x["to_kb"]) / 2, x["ratio"], None) for x in r]
log(f"ED5a: {kept} arm curves kept, {len(arms) - kept} dropped (< 5 bins with a ratio beyond {MASK} kb)")
bins = sorted({(x["from_kb"], x["to_kb"]) for rows in arms.values() for x in rows if x["from_kb"] >= MASK})
coh = medcurve(list(arms.values()), 10)
A += [("cohort median", "all arms", *c) for c in coh]
sheet("ED5a", ["curve", "arm"] + HB + ["arms in the median"], A)
# b: per-end curves (>= 6 usable bins), 350 drawn at random (seed 3), community medians (>= 20 values per bin)
usable = {k: [r for r in v if r.get("ratio") and r["from_kb"] >= MASK] for k, v in ends.items()}
usable = {k: v for k, v in usable.items() if len(v) >= 6}
log(f"ED5b: {len(usable)} usable ends (>= 6 bins with a ratio beyond {MASK} kb), {len(ends) - len(usable)} dropped")
random.seed(3); shown = random.sample(sorted(usable), min(350, len(usable)))
B = [("end (grey)", k, r["from_kb"], r["to_kb"], (r["from_kb"] + r["to_kb"]) / 2, r["ratio"], None) for k in shown for r in usable[k]]
for c in TIERS:
    sub = [v for k, v in usable.items() if comm.get(k.split("|")[1]) == c]
    if len(sub) < 3:
        log(f"ED5b: {c} dropped, {len(sub)} ends"); continue
    B += [("community median", c, *x) for x in medcurve(sub, 20)]
    log(f"ED5b: {c} median over {len(sub)} ends")
sheet("ED5b", ["curve", "end (individual|arm) or community"] + HB + ["ends in the median"], B)
# c: per-arm median ratio (bins from >= 10 kb, >= 5 values) by community tier
C, box = [], []
for c in ["C7", "C15", "C14", "C1", "C11", "C3", "C8", "other"]:
    vals = []
    for arm, rows in arms.items():
        if (comm.get(arm) != c) if c != "other" else (comm.get(arm) in TIERS):
            continue
        v = [x["ratio"] for x in rows if x.get("ratio") and x["from_kb"] >= 10]
        if len(v) >= 5:
            vals.append(st.median(v)); C.append((c, arm, comm.get(arm, "no community"), st.median(v), len(v)))
    if vals:
        s = boxplot_stats(vals)[0]; box.append((c, len(vals), s["whislo"], s["q1"], s["med"], s["q3"], s["whishi"]))
sheet("ED5c", ["box", "arm", "arm community", "per-arm median ratio (bins >= 10 kb)", "bins in the arm median"], C)
sheet("ED5c_box", ["box (left to right)", "arms", "lower whisker", "first quartile", "median", "third quartile", "upper whisker (1.5 IQR rule, outliers not drawn)"], box)
wb.save(a.out); log(f"wrote {a.out}")
first = [c for c in coh if c[0] < 8]; far = [c for c in coh if c[0] >= 300]
log(f"VERIFY cohort median (panel a) within the first 8 kb: {[(c[0], c[1], round(c[3], 2)) for c in first]} (caption about 1.3); "
    f"beyond 300 kb: {[(c[0], c[1], round(c[3], 2)) for c in far]} (caption 6-7)")
log(f"VERIFY panel titles: cohort median over {kept} arms (legend 48 arms); {len(usable)} usable ends (title 12307 shown)")
