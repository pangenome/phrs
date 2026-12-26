#!/usr/bin/env python3
"""Source Data for Extended Data Fig. 3 (fig:ed3): the correlations that make_ed3_mapping_quality.R draws.

usage (repo root): python3 submission/scripts/source_data/make_source_data_ed1.py [INPUT] [OUT_XLSX]
Input: data/audit_sources/contact3d/mapq.txt, the RESULT lines of scripts/hic/mapq_sweep/twin_mapq.sbatch.
out: submission/source_data/Source_Data_ED3.xlsx
"""
import collections, datetime, re, sys
import pandas as pd
def log(m): print(f"[{datetime.datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}] {m}", flush=True)
D, OUT = sys.argv[1:] + ["data/audit_sources/contact3d/mapq.txt", "submission/source_data/Source_Data_ED3.xlsx"][len(sys.argv) - 1:]
MAP = {"CHM13": "CHM13 Hi-C", "HG002": "HG002 Hi-C", "porec": "HG002 Pore-C", "cifi": "HG002 CiFi"}; R = collections.defaultdict(list); n = 0
for l in open(D):
    m = re.match(r"RESULT (\w+) seed (\w+) MAPQ>=(\d+) (\d+) (\S+)\t.* ends with a weight (\d+) of (\d+)", l); assert m, l; n += 1
    if m[4] == "50000": R[m[1]].append((MAP[m[1]], "real map" if m[2] == "real" else f"no contact between chromosomes, seed {m[2]}", int(m[3]), None if m[5] == "NA" else float(m[5]), int(m[6]), int(m[7])))
log(f"read {D}: {n} lines, {sum(map(len, R.values()))} at 50 kb"); assert all(len(v) == 24 for v in R.values()) and list(R.keys() ^ MAP.keys()) == []
with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    for sheet, k in zip(("ED3a", "ED3b", "ED3c", "ED3d"), MAP):
        t = pd.DataFrame(sorted(R[k], key=lambda x: (x[1] != "real map", x[1], x[2])), columns=["map", "contacts among chromosome ends", "mapping quality, at least", "arm-level Mantel rho at 50 kb (empty: not computable)", "PHRs with a balancing weight", "PHRs"]); t.to_excel(xw, sheet_name=sheet, index=False); log(f"sheet {sheet}: {MAP[k]}, {len(t)} rows, {int(t.iloc[:, 3].isna().sum())} not computable")
