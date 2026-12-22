#!/usr/bin/env python3
"""Source Data for Extended Data Fig. 2 (copy-number-aware functional heatmap), one sheet: ED2.

Reads the tables written by make_functional_component_heatmap.R in the 754-seed run of
scripts/community_rerun/ed2_partition.sh (the run whose community_order PDF is the submitted ED2):
  functional_component_arm_matrix.tsv     class x arm gene-copy counts (copy_burden)
  functional_component_arm_orderings.tsv  column order; the figure uses ordering == community_order
Rows are the six classes top to bottom as drawn (class_order of the R script), columns the 48 ends left to right.
Usage: python3 make_source_data_ed2.py [ED2_DIR] [OUT_XLSX]
"""
import csv, os, sys, datetime, collections, openpyxl

R = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
D = sys.argv[1] if len(sys.argv) > 1 else f"{R}/paper_prep/_brainstorming/chm13_copy_enrichment/ontology_final/heatmap"
OUT = sys.argv[2] if len(sys.argv) > 2 else f"{R}/submission/source_data/Source_Data_ED2.xlsx"
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", flush=True)
CLASSES = ["DUX4_ZGA_TRANSCRIPTION_NUCLEAR_ENVELOPE_CELL_CYCLE", "WASH_ENDOSOMAL_ACTIN_EXOCYST", "DDX11_HELICASE_CHROMOSOME",
           "SEPTIN14_SEPTIN_CYTOKINESIS", "WBP1L_CXCL12_SIGNALING", "RPL23A_RIBOSOMAL_NUCLEOLAR"]  # top to bottom

rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
log(f"inputs: {D}/functional_component_arm_matrix.tsv, {D}/functional_component_arm_orderings.tsv; output {OUT}")
mat, orders = rd(f"{D}/functional_component_arm_matrix.tsv"), rd(f"{D}/functional_component_arm_orderings.tsv")
order = sorted((r for r in orders if r["ordering"] == "community_order"), key=lambda r: int(r["position"]))
log(f"orderings: {len(orders)} rows, kept {len(order)} community_order rows, dropped {len(orders) - len(order)} (nj_order, not drawn)")
assert len(order) == 48 and len({r["chrom_arm"] for r in order}) == 48, "expected 48 distinct ends"
cell = {(r["class_id"], r["chrom_arm"]): r for r in mat}
assert len(cell) == len(mat) == 6 * 48, f"matrix has {len(mat)} rows, {len(cell)} distinct cells, expected 288"
assert {c for c, _ in cell} == set(CLASSES), "class set differs from the six drawn classes"
log(f"matrix: {len(mat)} cells, all kept")
for (c, a), r in cell.items():
    assert r["community"] == next(o["community"] for o in order if o["chrom_arm"] == a), f"community mismatch at {a}"

wb = openpyxl.Workbook(); ws = wb.active; ws.title = "ED2"
lab = lambda c: cell[(c, order[0]["chrom_arm"])]
ws.append(["functional class (row, top to bottom)", "class label as drawn", "chromosome end (column, left to right) ->"] + [o["chrom_arm_label"] for o in order])
ws.append(["", "", "arm-level community (754-seed partition; NO_SIGNAL_ARM = PHR-free, gray)"] + [o["community"] for o in order])
for c in CLASSES:
    ws.append([c, lab(c)["display_label"], "CHM13 gene copies in PHRs (count)"] + [int(cell[(c, o["chrom_arm"])]["copy_burden"]) for o in order])
os.makedirs(os.path.dirname(OUT), exist_ok=True); wb.save(OUT)
log(f"wrote {OUT}: sheet ED2, {len(CLASSES)} class rows x {len(order)} end columns (+2 header rows)")

# verification against the caption (41 PHR-bearing + 7 PHR-free ends, six classes) and Results text
nsig = sum(o["community"] != "NO_SIGNAL_ARM" for o in order)
log(f"VERIFY ends: PHR-bearing {nsig} (caption 41), PHR-free {48 - nsig} (caption 7), classes {len(CLASSES)} (caption 6)")
byc = collections.defaultdict(int)
for o in order:
    byc[o["community"]] += int(cell[("SEPTIN14_SEPTIN_CYTOKINESIS", o["chrom_arm"])]["copy_burden"])
log(f"VERIFY SEPTIN14 copies by community: {dict(sorted((k, v) for k, v in byc.items() if v))} (text: C3 and C8 three copies each, plus C5, C11, C12)")
for c in ("WBP1L_CXCL12_SIGNALING", "RPL23A_RIBOSOMAL_NUCLEOLAR"):
    cs = sorted({o["community"] for o in order if int(cell[(c, o["chrom_arm"])]["copy_burden"]) > 0})
    log(f"VERIFY {c} communities with copies: {cs} (text: WBP1L C3 and C11; RPL23A five communities)")
dux = {o["chrom_arm_label"]: int(cell[(CLASSES[0], o["chrom_arm"])]["copy_burden"]) for o in order if int(cell[(CLASSES[0], o["chrom_arm"])]["copy_burden"]) > 0}
log(f"VERIFY DUX4/ZGA copies per end: {dux} (text: CHM13 carries 34 DUX4 copies on each of 4q and 10q, in C1)")
