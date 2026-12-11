#!/usr/bin/env python3
"""Source Data for Extended Data Fig. 8 (UCSC hs1 browser screenshots, May 2026): per panel the CHM13 window drawn, the PHR
interval of the chm13.phrs.bed custom track shown in it, its partner chromosomes and the browser position.
usage (repo root): python3 submission/scripts/source_data/make_source_data_ed8.py
in: slides/chm13-phr-ucsc-browser/manifest.tsv (written by render_ucsc_browser_suite.py when the panels were rendered)
out: submission/source_data/Source_Data_ED8.xlsx, sheets ED8a, ED8b, ED8c."""
import csv, re, time, openpyxl
log = lambda s: print(f"[{time.strftime('%F %T')}] {s}", flush=True)
P = {"ED8a": ["chr4q", "chr10q"], "ED8b": ["chr10p", "chr18p"], "ED8c": ["chr5q", "chr6q"]}  # top, bottom (fix_fig3_sedef_label.py)
M = {r["label"]: r for r in csv.DictReader(open("slides/chm13-phr-ucsc-browser/manifest.tsv"), delimiter="\t")}
log(f"manifest rows {len(M)}")
H = ["panel_position", "arm", "chrom", "window_start_1based", "window_end_1based", "window_bp", "phr_start_0based", "phr_end_0based",
     "phr_bp", "partner_chromosomes", "ucsc_position", "track_hub", "image_file"]
wb = openpyxl.Workbook(); wb.remove(wb.active)
for sheet, arms in P.items():
    ws = wb.create_sheet(sheet); ws.append(H)
    for pos, a in zip(["top", "bottom"], arms):
        r = M[a]; hub = re.search(r"db=([^&]+)", r["ucsc_url"]).group(1)
        assert r["html_track_confirmed"] == "true", f"{a}: PHR track not confirmed in the browser HTML"
        ws.append([pos, a, r["chrom"], int(r["browser_start1"]), int(r["browser_end1"]), int(r["browser_window_bp"]), int(r["bed_start0"]),
                   int(r["bed_end0"]), int(r["bed_end0"]) - int(r["bed_start0"]), r["bed_field4"], r["ucsc_position_display"], hub, r["image_path"].split("/")[-1]])
        log(f"{sheet} {pos} {a}: window {r['ucsc_position_display']}, PHR {r['bed_start0']}-{r['bed_end0']}")
wb.save("submission/source_data/Source_Data_ED8.xlsx"); log("wrote submission/source_data/Source_Data_ED8.xlsx")
