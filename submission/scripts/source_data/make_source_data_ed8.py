#!/usr/bin/env python3
"""Source Data for Extended Data Fig. 1 (UCSC hs1 browser screenshots, May 2026): per panel the CHM13 window drawn, the PHR
interval and its partner chromosomes of the final call, and the browser position. The interval of the custom track drawn in the
screenshot must equal the final one within 1 base.
usage (repo root): python3 submission/scripts/source_data/make_source_data_ed8.py
in: slides/chm13-phr-ucsc-browser/manifest.tsv (written by render_ucsc_browser_suite.py when the panels were rendered),
    data/chm13.phrs.final.bed, data/all-vs-all.1Mb.p95.id95.len.final33.tsv
out: submission/source_data/Source_Data_ED1.xlsx, sheets ED1a, ED1b, ED1c."""
import csv, re, time, openpyxl
log = lambda s: print(f"[{time.strftime('%F %T')}] {s}", flush=True)
P = {"ED1a": ["chr4q", "chr10q"], "ED1b": ["chr10p", "chr18p"], "ED1c": ["chr5q", "chr6q"]}  # top, bottom (fix_fig3_sedef_label.py)
M = {r["label"]: r for r in csv.DictReader(open("slides/chm13-phr-ucsc-browser/manifest.tsv"), delimiter="\t")}
B = {l.split()[3].replace("_", ""): [int(x) for x in l.split()[1:3]] for l in open("data/chm13.phrs.final.bed")}
C = {r["seq"].split("_chr")[1].replace("_", "")[:-3]: r["chrs_involved"] for r in csv.DictReader(open("data/all-vs-all.1Mb.p95.id95.len.final33.tsv"), delimiter="\t") if r["seq"].startswith("CHM13#")}
log(f"manifest rows {len(M)}, final CHM13 PHRs {len(B)}, CHM13 flanks {len(C)}")
H = ["panel_position", "arm", "chrom", "window_start_1based", "window_end_1based", "window_bp", "phr_start_0based", "phr_end_0based",
     "phr_bp", "partner_chromosomes", "ucsc_position", "track_hub", "image_file"]
wb = openpyxl.Workbook(); wb.remove(wb.active)
for sheet, arms in P.items():
    ws = wb.create_sheet(sheet); ws.append(H)
    for pos, a in zip(["top", "bottom"], arms):
        r = M[a]; hub = re.search(r"db=([^&]+)", r["ucsc_url"]).group(1)
        assert r["html_track_confirmed"] == "true", f"{a}: PHR track not confirmed in the browser HTML"
        s, e = B[a]; assert abs(s - int(r["bed_start0"])) <= 1 and abs(e - int(r["bed_end0"])) <= 1, f"{a}: drawn interval differs from the final one"
        ws.append([pos, a, r["chrom"], int(r["browser_start1"]), int(r["browser_end1"]), int(r["browser_window_bp"]), s, e, e - s,
                   C[a[3:]], r["ucsc_position_display"], hub, r["image_path"].split("/")[-1]])
        log(f"{sheet} {pos} {a}: window {r['ucsc_position_display']}, PHR {s}-{e} (drawn {r['bed_start0']}-{r['bed_end0']}), partners {C[a[3:]]} (track of the screenshot {r['bed_field4']})")
wb.save("submission/source_data/Source_Data_ED1.xlsx"); log("wrote submission/source_data/Source_Data_ED1.xlsx")
