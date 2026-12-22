#!/usr/bin/env python3
"""Source Data for the pedigree figure, Extended Data Fig. 7 (one sheet per panel; panel A is the pedigree drawing), from files in the repo.

usage (repo root): python3 submission/scripts/make_pedigree_source_data.py
ED7b: the 2 kb windows of panel b (submission/scripts/figures/make_fig5_zoom.R, paternal chr9 of PAN027, 136.13-136.19 Mb in v1.1 coordinates): same-chromosome
  best match against the released assemblies (v1.3.1) and same-chromosome and other-chromosome best matches against the corrected assemblies (v1.3.2).
ED7c: the runs from PAN011 to PAN027 in submission/supporting_material/Fig5_pedigree_runs.tsv, with their comparison with the inherited copy.
  direct_scan 1 = drawn in panel c. The grey same-chromosome chains come from the corrected class-winner table, which is in data/.
out: submission/source_data/Source_Data_ED7.xlsx"""
import csv, gzip
import openpyxl
OUT, SH, SH_CORR = "submission/source_data", 7731, 67  # bp from v1.1 to v1.3.1 and from v1.3.2 to v1.3.1 coordinates at this end
REL, CORR = (f"data/fig5_{v}_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz" for v in ("rel131", "v132")); RUNS = "submission/supporting_material/Fig5_pedigree_runs.tsv"
print(f"inputs: ED7b released {REL}, corrected {CORR}, window shift {SH}; ED7c {RUNS}; out {OUT}")
def save(name, sheets):
    wb = openpyxl.Workbook(); wb.remove(wb.active)
    for k, rows in sheets.items():
        ws = wb.create_sheet(k)
        for r in rows: ws.append(list(r))
    wb.save(f"{OUT}/{name}.xlsx")
    print(f"wrote {OUT}/{name}.xlsx: " + ", ".join(f"{k} {len(v) - 1} rows" for k, v in sheets.items()))
def win(path, release, classes, fs):
    rows = []
    for r in csv.DictReader(gzip.open(path, "rt"), delimiter="\t"):
        if r["query_chrom"] == "chr9" and int(r["start"]) + fs >= 136130000 + SH and int(r["end"]) + fs <= 136190000 + SH and r["winner_class"] in classes:
            rows.append((release, int(r["start"]), int(r["end"]), r["winner_class"], r["other_seq"], float(r["estimated.identity"])))
    return rows
b = [("assemblies", "PAN027_paternal_chr9_start", "PAN027_paternal_chr9_end", "winner_class", "PAN011_sequence", "best_match_identity")]
b += win(REL, "released", {"same_chrom"}, 0)
b += win(CORR, "corrected", {"same_chrom", "interchrom"}, SH_CORR)
def num(x):  # numbers as numbers in the sheet, text stays text
    for t in (int, float):
        try: return t(x)
        except ValueError: pass
    return x
c = [tuple(l.rstrip("\n").split("\t")) for l in open(RUNS)]
c = c[:1] + [tuple(num(x) for x in r) for r in c[1:] if r[0] == "PAN011_to_PAN027"]
save("Source_Data_ED7", {"ED7b": b, "ED7c": c})
