#!/usr/bin/env python3
"""Source Data for the pedigree figure, Extended Data Fig. 7 (one sheet per panel; panel A is the pedigree drawing), from files in the repo.

usage (repo root): python3 submission/scripts/make_pedigree_source_data.py
ED7 B: the 2 kb windows of panel B (make_fig5_zoom.R, SELF.p chr9 136.13-136.19 Mb): same-chromosome best match against the
  released assemblies (data/fig5_PAN027pat_vs_PAN011_joint...) and same-chromosome and non-homologous best matches against the
  corrected assemblies (data/fig5_corrected_v11_PAN027pat_vs_PAN011_joint...).
ED7 C: the drawn non-homologous runs (scripts/pedigree/fig5_v131_check/results/fig5_final/PAN027pat_vs_PAN011_joint.whole_genome_ribbon_runs.tsv);
  the gray same-chromosome chains come from the corrected class-winner table, which is in data/.
out: submission/source_data/Source_Data_ED7.xlsx
Submitted file (WashU v1.3.2): PSD_REL=data/fig5_rel131_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz
  PSD_CORR=data/fig5_v132_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz PSD_RUNS=data/PAN027pat_vs_PAN011_joint.v132.whole_genome_ribbon_runs.tsv
  PSD_SHIFT=7731 PSD_CORR_SHIFT=67 (runs table copied from octopus01:/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/cenfix/own/runs/pat/).
Environment (defaults = the v1.1 files above): PSD_OUT, PSD_REL, PSD_CORR (class winners), PSD_RUNS (ED7 C runs),
  PSD_SHIFT (bp added to the ED7 B window 136,130,000-136,190,000, e.g. 7731 for v1.3.1 coordinates),
  PSD_REL_SHIFT / PSD_CORR_SHIFT (bp added to a table's positions before the window test; rows keep their own coordinates).
"""
import csv, gzip, os
import openpyxl
E = os.environ.get; OUT = E("PSD_OUT", "submission/source_data"); os.makedirs(OUT, exist_ok=True); SH = int(E("PSD_SHIFT", "0"))
REL = E("PSD_REL", "data/fig5_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz")
CORR = E("PSD_CORR", "data/fig5_corrected_v11_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz")
RUNS = E("PSD_RUNS", "scripts/pedigree/fig5_v131_check/results/fig5_final/PAN027pat_vs_PAN011_joint.whole_genome_ribbon_runs.tsv")
print(f"inputs: ED7b released {REL}, corrected {CORR}, window shift {SH}; ED7c {RUNS}; out {OUT}")
def save(name, sheets):
    wb = openpyxl.Workbook(); wb.remove(wb.active)
    for k, rows in sheets.items():
        ws = wb.create_sheet(k)
        for r in rows: ws.append(list(r))
    wb.save(f"{OUT}/{name}.xlsx")
    print(f"wrote {OUT}/{name}.xlsx: " + ", ".join(f"{k} {len(v) - 1} rows" for k, v in sheets.items()))
def win(path, release, classes, fs=0):
    rows = []
    for r in csv.DictReader(gzip.open(path, "rt"), delimiter="\t"):
        if r["query_chrom"] == "chr9" and int(r["start"]) + fs >= 136130000 + SH and int(r["end"]) + fs <= 136190000 + SH and r["winner_class"] in classes:
            rows.append((release, int(r["start"]), int(r["end"]), r["winner_class"], r["other_seq"], float(r["estimated.identity"])))
    return rows
b = [("assemblies", "PAN027_paternal_chr9_start", "PAN027_paternal_chr9_end", "winner_class", "PAN011_sequence", "best_match_identity")]
b += win(REL, "released", {"same_chrom"}, int(E("PSD_REL_SHIFT", "0")))
b += win(CORR, "corrected", {"same_chrom", "interchrom"}, int(E("PSD_CORR_SHIFT", "0")))
def num(x):  # numbers as numbers in the sheet, text stays text
    for t in (int, float):
        try: return t(x)
        except ValueError: pass
    return x
c = [tuple(l.rstrip("\n").split("\t")) for l in open(RUNS)]
c = c[:1] + [tuple(num(x) for x in r) for r in c[1:]]
save("Source_Data_ED7", {"ED7b": b, "ED7c": c})
