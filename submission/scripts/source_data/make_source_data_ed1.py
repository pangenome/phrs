#!/usr/bin/env python3
"""Source Data for Extended Data Fig. 1 (fig:ed1): one sheet per panel, the values make_ed1_human_contacts.R draws.

usage (repo root): python3 submission/scripts/source_data/make_source_data_ed1.py
Inputs as `DATA_DIR=data/final33 Rscript submission/scripts/figures/make_ed1_human_contacts.R`: per inter-chromosomal PHR
sequence pair, Jaccard similarity and mean ICE-balanced contact per 20 kb bin pair, panels a CHM13 Hi-C, b HG002 Hi-C, c HG002 CiFi.
out: submission/source_data/Source_Data_ED1.xlsx
"""
import datetime, os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

def log(m): print(f"[{datetime.datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}] {m}", flush=True)

OUT = "submission/source_data/Source_Data_ED1.xlsx"
PANELS = {"ED1a": ("CHM13 Hi-C", "data/final33/human_CHM13_hic_20000bp_seqlevel.tsv", 0.738, 688),
          "ED1b": ("HG002 Hi-C", "data/final33/human_HG002_hic_20000bp_seqlevel.tsv", 0.618, 2830),
          "ED1c": ("HG002 CiFi", "data/final33/human_HG002_cifi_20000bp_seqlevel.tsv", 0.198, 2757)}
X, CONTACT = "Jaccard similarity (fraction, x axis)", "contact (mean ICE-balanced contact per 20 kb bin pair)"

def scatter(path):
    """Pairs as the R generator keeps them: inter-chromosomal, non-NA jaccard and contact; zero contact drawn at min positive / 2."""
    d = pd.read_csv(path, sep="\t")
    log(f"read {path}: {len(d)} rows")
    intra = d.chr_a == d.chr_b; na = d.jaccard.isna() | d.hic_contact_norm.isna()
    log(f"dropped {int(intra.sum())} same-chromosome pairs, {int((na & ~intra).sum())} pairs with NA jaccard or contact")
    d = d[~intra & ~na].reset_index(drop=True)
    floor = d.hic_contact_norm[d.hic_contact_norm > 0].min() / 2
    y = np.maximum(d.hic_contact_norm, floor)
    slope, icpt = np.polyfit(d.jaccard, np.log10(y), 1)
    log(f"kept {len(d)} pairs, {int((d.hic_contact_norm == 0).sum())} with zero contact drawn at floor {floor:.6g}; fit log10(y) = {icpt:.6g} + {slope:.6g} x")
    t = pd.DataFrame({"PHR sequence A": d.seq_a, "arm A": d.arm_a, "PHR sequence B": d.seq_b, "arm B": d.arm_b,
                      "PHR sequence A length (bp)": d.size_a, "PHR sequence B length (bp)": d.size_b, X: d.jaccard,
                      "summed contact (ICE-balanced)": d.hic_contact_raw, "valid 20 kb bin pairs (count)": d.hic_bins,
                      CONTACT: d.hic_contact_norm, "plotted y (contact, zero raised to floor; log10 axis)": y})
    trailer = [("n pairs", len(t)), ("Spearman rho (Jaccard vs contact)", spearmanr(t[X], t[CONTACT])[0]),
               ("zero-contact floor (min positive contact / 2)", floor),
               ("fit line: log10(plotted y) = intercept + slope * Jaccard; intercept", icpt), ("fit line slope", slope)]
    return t, trailer

log(f"inputs: " + "; ".join(f"{k} {v[0]} {v[1]}" for k, v in PANELS.items()) + f"; out {OUT}")
tabs = {k: scatter(v[1]) for k, v in PANELS.items()}
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    for k, (t, tr) in tabs.items():
        t.to_excel(xw, sheet_name=k, index=False)
        pd.DataFrame(tr).to_excel(xw, sheet_name=k, index=False, header=False, startrow=len(t) + 2)
log(f"wrote {OUT}: " + ", ".join(f"{k} {len(t)} rows" for k, (t, _) in tabs.items()))
for k, (name, _, rho_ref, n_ref) in PANELS.items():
    s = pd.read_excel(OUT, sheet_name=k, nrows=len(tabs[k][0]))
    rho = spearmanr(s[X], s[CONTACT])[0]; nz = int((s[CONTACT] > 0).sum())
    log(f"verify {k} {name} from sheet: n {len(s)} (stated {n_ref}), Spearman rho {rho:.6f} -> {rho:.3f} (stated {rho_ref:.3f}), non-zero contact {nz}")
    if len(s) != n_ref or round(rho, 3) != rho_ref: sys.exit(f"FAILED: {k} {name} n or rho differs from the caption")
log("done")
