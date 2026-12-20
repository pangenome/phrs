#!/usr/bin/env python3
"""Source Data for Extended Data Fig. 6 (divergence ratio of each arm within and beyond 10 kb of the telomere): sheet ED6,
one row per drawn arm with its community, the group it is drawn in, and the plotted ratios with the aligned bases and
divergences behind them. Input: data/audit_sources/terra/telomere_profile_arms.tsv (scripts/ci/telomere_profile_arms.py).
The file name keeps the numbering before 2026-12-19.
Usage: python3 make_source_data_ed5.py [--tsv T] [--out XLSX]
"""
import argparse, csv, datetime, os, openpyxl
R = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
ap = argparse.ArgumentParser()
ap.add_argument("--tsv", default=f"{R}/data/audit_sources/terra/telomere_profile_arms.tsv"); ap.add_argument("--out", default=f"{R}/submission/source_data/Source_Data_ED6.xlsx")
a = ap.parse_args()
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", flush=True)
log(f"input {a.tsv}, output {a.out}")
DRAWN = ("C7", "C15", "C14", "C1", "C11", "C3", "C8")  # communities drawn apart (TIERS of figure_ed6_telomere_profile.py)
rows = list(csv.DictReader(open(a.tsv), delimiter="\t")); keep = [r for r in rows if "NA" not in (r["ratio_0-10kb"], r["ratio_10-500kb"])]
log(f"{len(rows)} arms read, {len(keep)} drawn, {len(rows) - len(keep)} dropped (no ratio in one of the two zones)")
num = lambda v: float(v) if "." in v else int(v)
wb = openpyxl.Workbook(); ws = wb.active; ws.title = "ED6"; cols = [c for c in rows[0] if c not in ("arm", "community")]
ws.append(["arm", "community", "group in the figure"] + cols)
for r in keep: ws.append([r["arm"], r["community"], r["community"] if r["community"] in DRAWN else "other"] + [num(r[c]) for c in cols])
wb.save(a.out); log(f"sheet ED6: {len(keep)} rows, wrote {a.out}")
