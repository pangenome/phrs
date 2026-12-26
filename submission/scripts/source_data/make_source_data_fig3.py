#!/usr/bin/env python3
"""Source Data for main Fig. 3 (fig:fig3): one sheet per panel, the values that make_fig3_contacts.R draws, and the three tables that it reads.

usage (repo root): python3 submission/scripts/source_data/make_source_data_fig3.py [INPUT_DIR] [OUT_XLSX] [TABLE_DIR]
Inputs (data/audit_sources/contact3d): direction/d.MAP.tsv (scripts/hic/contact_direction.py), ratio/{main,more}.tsv (scripts/hic/contact_certain_ratio.py), nb/LOW.HIGH.tsv (the same program on the tables of scripts/hic/neighbour_contacts.py).
out: submission/source_data/Source_Data_Fig3.xlsx and data/final33/fig3_contacts/{direction,ratio,near}.tsv
"""
import csv, datetime, os, sys
import pandas as pd
sys.path.insert(0, "scripts/hic"); from contact_text_values import load, MAP
def log(m): print(f"[{datetime.datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}] {m}", flush=True)
D, OUT, TAB = (sys.argv[1:] + ["data/audit_sources/contact3d", "submission/source_data/Source_Data_Fig3.xlsx", "data/final33/fig3_contacts"][len(sys.argv) - 1:])
GROUP = ("all chromosome ends", "without acrocentric short arms", "also without X and Y"); Q = ("ratio", "low", "high")
V = load(D); log(f"input {D}, output {OUT} and {TAB}")
direction = [(m, k, V[f"n_{m}_{s}"], V[f"reads_{m}_{s}"], V[f"dir_{m}_{s}"], V[f"dirse_{m}_{s}"]) for m in MAP for s, k in (("cert", "certain"), ("one", "one chromosome explains it"))]
ratio = [(n, l, *(V[f"{'all' if n == 'four maps' else n}_3_{l}_sim_{q}"] for q in Q)) for n in ("four maps", *MAP) for l in range(3)]
near = [("inside the PHR", l, *(V[f"all_3_{l}_sim_{q}"] for q in Q)) for l in range(3)] + [("inside, unambiguous arm", l, *(V["more", "all", 3, l, "read", "UNIQUE=1", f"sim_{q}"] for q in Q)) for l in range(3)]
for d, n in (("0.100", "0-100 kb"), ("100.600", "100-600 kb"), ("600.1000", "600-1,000 kb")):
    r = {(int(x[2]), x[5]): x[6] for x in csv.reader(open(f"{D}/nb/{d}.tsv"), delimiter="\t") if x[1] == "3" and x[0].count("+") == 5}; near += [(n, l, *(float(r[l, f"sim_{q}"]) for q in Q)) for l in range(3)]
T = {"direction": pd.DataFrame(direction, columns=["map", "kind", "contacts", "reads", "same_pct", "se"]), "ratio": pd.DataFrame(ratio, columns=["map", "left_out", *Q]), "near": pd.DataFrame(near, columns=["place", "left_out", *Q])}
assert [len(t) for t in T.values()] == [8, 15, 15] and not any(t.isna().any().any() for t in T.values()); os.makedirs(TAB, exist_ok=True)
for k, t in T.items(): t.to_csv(f"{TAB}/{k}.tsv", sep="\t", index=False); log(f"wrote {TAB}/{k}.tsv, {len(t)} rows")
name = {"left_out": "chromosome ends", "ratio": "contact density ratio, most similar quarter of the pairs of arms with shared sequence against the less similar half", "low": "95% interval, low", "high": "95% interval, high", "same_pct": "contacts with the same direction (%)", "se": "standard error (percentage points)", "reads": "reads or read pairs"}
with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    for sheet, (k, t) in zip(("Fig3a", "Fig3b", "Fig3c"), T.items()):
        if "left_out" in t: t = t.assign(left_out=[GROUP[i] for i in t.left_out])
        if "map" in t: t = t.assign(map=[MAP.get(m, m) for m in t["map"]])
        t.rename(columns=name).to_excel(xw, sheet_name=sheet, index=False); log(f"sheet {sheet}: {len(t)} rows")
