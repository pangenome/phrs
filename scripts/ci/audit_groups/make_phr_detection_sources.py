#!/usr/bin/env python3
"""Compact source tables of the audit group phr_detection, derived from read-only files on octopus01 (no file is written there).
One section per run, the table goes to stdout and the log to stderr, so the result is saved on this computer:
  ssh octopus01 python3 - SECTION < make_phr_detection_sources.py | xz -9e > OUT
(make_phr_detection_sources.sh runs every section.) P = /moosefs/guarracino/HPRCv2/PHR_III, C = $P/flank5mb/check/out.
Sections
  variants     variant, seq, region_start, region_end of the six threshold and mask calls (C/w500final33.<variant>.f773342.calls.tsv)
  cnt3_gained  flanks that have a PHR with --min-count 3 and none in the final call, with the partner arms of the PHR
  lost_windows flanks whose PHR of the final call is lost under sat+tel+te masking, with the number of windows that the masked
               call tested inside the final PHR (C/w500final33.masksatelteskip.f773342.per_window.tsv, 34.7 MB, skipped windows have no row)
  sd_subset    rows of chm13v2.0_SD.full.bed (SEDEF, 44 columns) between chr4, chr10 and chr18, the three chromosomes of the 4q/10q and 10p/18p systems
  kmer_regions mash call of the alignment-free check: every row of kfinal33/run/call.regions.tsv (flank, region_start, region_end of the 16,054 flanks with a k-mer PHR)
  gaps         NOT RUN (the per-window table of the final call has 92 MB, above the 50 MB read limit of the audit task): per PHR of the final call,
               the failed windows between passing windows and next to the telomere, the logic of scripts/phr-detection/phr_call_summary.py.
               usage: python3 - gaps [CALLS PER_WINDOW] (default the final call w500final33.f773342); tested on the 19 MB w500acroPAR call
  yq_paf       alignments of the 5 Mb chrY q-arm flank of HG002 haplotype 1 (sat5mb/paf_rev_F001/..._chrY_qarm.paf.gz, 3,680 records),
               the first twelve columns and the gi tag, without the CIGAR string"""
import collections, csv, gzip, sys, time
P = "/moosefs/guarracino/HPRCv2/PHR_III"; C = f"{P}/flank5mb/check/out"; FINAL = f"{C}/w500final33.f773342.calls.tsv"
VARIANTS = ("id097", "id099", "cnt3", "cnt10", "masksattelskip", "masksatelteskip")
log = lambda *a: print(time.strftime("%F %T %Z"), *a, file=sys.stderr, flush=True)
HEAD = ["seq", "arm", "self_chr", "region_start", "region_end", "chrs_involved", "arms_involved"]
def calls(path):
    rows = list(csv.DictReader(open(path), delimiter="\t")); assert list(rows[0]) == HEAD, (path, list(rows[0])); log(f"read {path}: {len(rows)} flanks, {sum(r['region_start'] != '.' for r in rows)} with a PHR"); return rows
out = lambda *f: print("\t".join(map(str, f)))
sec = sys.argv[1]; log(f"section {sec}")
if sec == "variants":
    fin = {r["seq"] for r in calls(FINAL)}; out("variant", "seq", "region_start", "region_end")
    for v in VARIANTS:
        rows = calls(f"{C}/w500final33.{v}.f773342.calls.tsv"); assert {r["seq"] for r in rows} == fin, v
        for r in rows: out(v, r["seq"], r["region_start"], r["region_end"])
elif sec == "cnt3_gained":
    fin = {r["seq"]: r for r in calls(FINAL)}; out("seq", "arm", "self_chr", "region_start", "region_end", "arms_involved"); n = 0
    for r in calls(f"{C}/w500final33.cnt3.f773342.calls.tsv"):
        if r["region_start"] != "." and fin[r["seq"]]["region_start"] == ".": out(r["seq"], r["arm"], r["self_chr"], r["region_start"], r["region_end"], r["arms_involved"]); n += 1
    log(f"{n} flanks with a PHR at --min-count 3 and none in the final call")
elif sec == "lost_windows":
    fin = {r["seq"]: r for r in calls(FINAL)}; msk = {r["seq"]: r for r in calls(f"{C}/w500final33.masksatelteskip.f773342.calls.tsv")}
    lost = {s: int(r["region_end"]) - int(r["region_start"]) for s, r in fin.items() if r["region_start"] != "." and msk[s]["region_start"] == "."}
    log(f"{len(lost)} PHRs of the final call lost under sat+tel+te masking"); tested = dict.fromkeys(lost, 0); rows = 0
    with open(f"{C}/w500final33.masksatelteskip.f773342.per_window.tsv") as fh:
        h = next(fh).rstrip("\n").split("\t"); i = {k: h.index(k) for k in ("seq", "dist_from_telomere")}
        for l in fh:
            x = l.split("\t"); rows += 1
            if x[i["seq"]] in lost and int(x[i["dist_from_telomere"]]) < lost[x[i["seq"]]]: tested[x[i["seq"]]] += 1
    log(f"per-window rows read {rows}"); out("seq", "arm", "final_phr_bp", "tested_windows_inside_final_phr")
    for s, L in lost.items(): out(s, fin[s]["self_chr"] + fin[s]["arm"][0], L, tested[s])
elif sec == "sd_subset":
    keep = {"chr4", "chr10", "chr18"}; n = k = 0
    for l in open(f"{P}/annotations/chm13_sd/chm13v2.0_SD.full.bed"):
        n += 1; f = l.rstrip("\n").split("\t")
        if l.startswith("#") or (f[0] in keep and f[9] in keep): print(l, end=""); k += 1
    log(f"SD rows read {n}, kept {k}")
elif sec == "kmer_regions":
    n = 0; out("seq", "region_start", "region_end")
    for l in open(f"{P}/flank5mb/kmer/kfinal33/run/call.regions.tsv"):
        n += 1; f = l.rstrip("\n").split("\t"); assert len(f) == 3, f; out(*f)
    log(f"rows read and written {n}")
elif sec == "gaps":
    cf, pf = sys.argv[2:4] if len(sys.argv) > 3 else (FINAL, f"{C}/w500final33.f773342.per_window.tsv"); plen = {r["seq"]: int(r["region_end"]) - int(r["region_start"]) for r in calls(cf) if r["region_start"] != "."}
    win = collections.defaultdict(list); n = 0
    for r in csv.DictReader(open(pf), delimiter="\t"):
        n += 1; k = r["seq"]
        if k in plen and int(r["dist_from_telomere"]) < plen[k]: win[k].append((int(r["dist_from_telomere"]), r["passes_threshold"] == "True"))
    log(f"per-window rows read {n}, PHRs {len(plen)}, PHRs with windows {len(win)}"); out("seq", "phr_bp", "windows", "failed_before_first_pass_kb", "gap_runs_kb")
    for k, w in win.items():
        w.sort(); ok = [p for _, p in w]; assert len(w) == plen[k] // 5000 and ok[-1], k; first = ok.index(True); runs = []; m = 0
        for p in ok[first:]:
            if p:
                if m: runs.append(m * 5)
                m = 0
            else: m += 1
        out(k, plen[k], len(w), first * 5, ",".join(map(str, runs)) or ".")
elif sec == "yq_paf":
    n = 0; out("query", "qlen", "qstart", "qend", "strand", "target", "tlen", "tstart", "tend", "matches", "block", "mapq", "gi")
    for l in gzip.open(f"{P}/flank5mb/sat5mb/paf_rev_F001/HG002_1_chrY_57430687_62430686_chrY_qarm.paf.gz", "rt"):
        f = l.rstrip("\n").split("\t"); n += 1; out(*f[:12], next(x for x in f[12:] if x.startswith("gi:f:"))[5:])
    log(f"{n} alignment records")
else: sys.exit(f"unknown section {sec}")
log("done")
