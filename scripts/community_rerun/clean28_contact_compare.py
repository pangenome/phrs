#!/usr/bin/env python3
"""Paper vs graph without the 28 ends: arm-level Mantel rho, within/between means and B/W (between mean over within
mean), Mann-Whitney p, and the per-pair Spearman rho of the figure tables (all pairs), from repository files.
usage: clean28_contact_compare.py  (run from the repository root)"""
import csv
from scipy.stats import spearmanr

P = "paper_prep/_brainstorming/similarity_contact_sources/global_test"; N = "paper_prep/_brainstorming/clean28_contact/global_test"
name = {"HG002_hic": "hg002", "CHM13_hic": "chm13", "HG002_porec": "hg002_porec", "HG002_cifi": "hg002_cifi"}
def gt(p):
    r = {x["test"]: x for x in csv.DictReader(open(p), delimiter="\t")}
    w, b = float(r["within_vs_between"]["within_mean"]), float(r["within_vs_between"]["between_mean"])
    return float(r["mantel"]["U_statistic"]), b / w, float(r["within_vs_between"]["p_value"])
print("| assay | resolution | Mantel paper | Mantel new | B/W paper | B/W new | within/between p paper | new |\n|---|---|---|---|---|---|---|---|")
for k, s in name.items():
    for r in (50000, 20000):
        a, b = gt(f"{P}/paper_{s}_{r}.global_test.tsv"), gt(f"{N}/{k}_{r}.global_test.tsv")
        print(f"| {k} | {r} | {a[0]:.3f} | {b[0]:.3f} | {a[1]:.4f} | {b[1]:.4f} | {a[2]:.2g} | {b[2]:.2g} |")
def rho(p):
    v = list(csv.DictReader(open(p), delimiter="\t"))
    return len(v), spearmanr([float(x["jaccard"]) for x in v], [float(x["hic_contact_norm"]) for x in v])[0]
print("\n| per-pair table (20 kb) | pairs paper | rho paper | pairs new | rho new |\n|---|---|---|---|---|")
for k in name:
    a, b = rho(f"data/human_{k}_20000bp_seqlevel.tsv"), rho(f"data/clean28/human_{k}_20000bp_seqlevel.tsv")
    print(f"| {k} | {a[0]} | {a[1]:.3f} | {b[0]} | {b[1]:.3f} |")
