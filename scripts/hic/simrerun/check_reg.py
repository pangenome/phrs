#!/usr/bin/env python3
"""Regression check of the rerun of the R1-M4 simulation chain on the paper PHR set (REG) against the 2026-11 run (ORIG =
simhic), read only on both. Every regular file that the rerun wrote (symlinks, logs, staged scripts, PDFs skipped) is
compared with its original: REG/upstream/<sample>_<res>/F with PHR_III/analysis/human/community_based/<res>bp/F,
REG/upstream/flank_<S>_50000/F with PHR_III/analysis/human/flanking/50000bp/F, every other path with the same path in ORIG.
mcool files: pixels at 5 kb (bins, bin1_id, bin2_id, count; HDF5 metadata such as the creation date always differ);
other files: bytes. Each file has a class: must (same script version and inputs as the original job, deterministic) or may
(script, environment or code version changed since the original job; the reason is printed). Extra checks: the real-read
rows of every errrate*/rates.tsv must be identical; sc_sources/sim_log_lines.tsv is compared without the log names
(job IDs) and timestamps. Writes OUT/report.tsv; exits 1 if a must file differs or is absent in the rerun while the
numbers script needs it.
usage: check_reg.py ORIG REG OUT_DIR"""
import filecmp, os, re, sys
import cooler, numpy as np
ORIG, REG, OUT = sys.argv[1:4]
AH = os.path.join(os.path.dirname(ORIG.rstrip("/")), "analysis/human")
os.makedirs(OUT, exist_ok=False)
log = lambda *m: print(*m, file=sys.stderr, flush=True)
SIMS = r"(null_pk40|chm13_null_pk40|chm13_null_rl150|porec_null_rk20|cifi_null_rk20)"
MAY = [  # (pattern on the REG relative path, reason)
    (r"^upstream/(?!HG002_50000/)", "2026-03-30 analyze_hic_communities.py command not identified; contact_stats.sbatch reproduced only the HG002 Hi-C 50 kb tables (job 2882800)"),
    (r"^upstream/HG002_50000/.*\.pdf$", "plot"),
    (rf"^{SIMS}/", "clean null simulation: sim_hic_null.py / sim_porec_null.py rewritten after jobs 2882447 2882907 2887477 2882915 2882916 started (draw order of the no-profile path unchanged in the diff, not tested); 2882447 ran with condatools/porec/1.0"),
    (r"^null_pk40/stats_", "jobs 2882739/2882740 ran contact_stats with the hicexplorer 3.7.4 python, now porec/1.0-rebuilt"),
    (r"^calib/(hg002_hic|hg002_hic_mapq[12]|chm13_hic|chm13_hic_mapq[12]|chm13_hic_rl150|chm13_hic_mapq[12]_rl150|hg002_porec_mq[01]|hg002_porec_mq0_v2|hg002_cifi_mq[01])\.", "calibration against a clean null simulation; calibrate_artefact.py versions a (not in git), b (deddebf), c (current)"),
    (r"^corrected_res/(control_cifi|hg002_hic|hg002_hic_mapq1|hg002_cifi|hg002_porec|chm13_hic|chm13_hic_mapq1|hg002_cifi_mq0|hg002_porec_mq0)/", "subtraction of a clean null simulation"),
    (r"^corrected/", "subtraction of a clean null simulation; subtract_artefact.py rewritten after the self-test 2887917"),
    (r"^errrate(2|5)_", "simulated rows: sim_hic_null.py / sim_porec_null.py before the --profile rewrite; scripts hic_error_rate v2/v4 -> v5, porec_error_rate v2 -> v3 (same behaviour for these arguments); real rows checked separately"),
    (r"^sc_sources/(global_test/null_(hic_hg002|hic_chm13|porec|cifi)_clean_|errrate/errrate[25]_)", "copy of a clean-simulation output (see above)"),
    (r"^sc_sources/global_test/paper_(?!hg002_50000)", "copy of an upstream table other than HG002 Hi-C 50 kb (see upstream)"),
    (r"^sc_sources/sim_log_lines\.tsv$", "log names carry job IDs, step lines carry timestamps (compared normalized)"),
    (r"^(armcov5|uniqbins5)/.*\.txt$", "stdout/stderr of contact_controls_r3m3.py"),
]
def where(rel):
    m = re.match(r"upstream/flank_(HG002|CHM13)_50000/(.+)", rel)
    if m: return f"{AH}/flanking/50000bp/{m.group(2)}"
    m = re.match(r"upstream/(HG002|CHM13|HG002_porec|HG002_cifi)_(50000|20000)/(.+)", rel)
    if m: return f"{AH}/community_based/{m.group(2)}bp/{m.group(3)}"
    return f"{ORIG}/{rel}"
def mcool_same(a, b):
    A, B = (cooler.Cooler(f"{p}::resolutions/5000") for p in (a, b))
    if not A.bins()[["chrom", "start", "end"]][:].equals(B.bins()[["chrom", "start", "end"]][:]): return False, "different bins"
    if A.info["nnz"] != B.info["nnz"]: return False, f"nnz {A.info['nnz']} vs {B.info['nnz']}"
    d = 0
    for lo in range(0, A.info["nnz"], 20000000):
        x, y = (c.pixels()[lo:lo + 20000000][["bin1_id", "bin2_id", "count"]].values for c in (A, B)); d += int((x != y).any(axis=1).sum())
    return d == 0, f"pixels {A.info['nnz']}, differing {d}"
def norm_simlog(p): return [re.sub(r"^\[[^]]+\] ", "", l.split("\t", 1)[1]) for l in open(p)]
def real_rows(p): return [l for l in open(p) if l.split("\t", 1)[0] == "real"]
SKIPD = {"logs", "inputs", "analysis", "numbers_files", "armcov_scripts", "uniqbins_scripts", "hicpro_logs", os.path.basename(OUT.rstrip("/"))}
rows = []; nmust_bad = 0
for root, dirs, files in os.walk(REG):
    dirs[:] = [d for d in dirs if d not in SKIPD and not os.path.islink(os.path.join(root, d))]
    for f in sorted(files):
        p = os.path.join(root, f); rel = os.path.relpath(p, REG)
        if os.path.islink(p) or "/" not in rel and re.search(r"\.(py|sh|sbatch)$|^(jobs|numbers_map)\.tsv$", f) or f.endswith(".pdf"): continue
        cls, why = "must", ""
        for pat, r in MAY:
            if re.search(pat, rel): cls, why = "may", r; break
        o = where(rel)
        if not os.path.exists(o): st, det = "absent_in_simhic", o
        elif f.endswith(".mcool"): same, det = mcool_same(p, o); st = "identical" if same else "DIFFERENT"
        elif rel == "sc_sources/sim_log_lines.tsv": st = "identical_normalized" if norm_simlog(p) == norm_simlog(o) else "DIFFERENT"; det = "log names and timestamps removed"
        else: st = "identical" if filecmp.cmp(p, o, shallow=False) else "DIFFERENT"; det = ""
        if re.match(r"(errrate[0-9]*_[^/]+|sc_sources/errrate/[^/]+)", rel) and rel.endswith("rates.tsv") and os.path.exists(o):
            rr = real_rows(p) == real_rows(o); det += f"; real rows {'identical' if rr else 'DIFFERENT'} ({len(real_rows(p))} rows)"
            if not rr: nmust_bad += 1
        if cls == "must" and st == "DIFFERENT": nmust_bad += 1
        rows.append((rel, o, cls, st, det, why))
need = [l.rstrip("\n").split("\t")[1] for l in list(open(f"{REG}/numbers_map.tsv"))[1:]]
miss = [s for s in need if not s.startswith("SPECIAL") and not os.path.exists(f"{REG}/{s}") and not re.search(r"errrate/errrate(_|3_|4_)", s)]
with open(f"{OUT}/report.tsv", "w") as w:
    w.write("rerun_path\toriginal_path\tclass\tstatus\tdetail\treason_may_differ\n")
    for r in rows: w.write("\t".join(r) + "\n")
    for s in miss: w.write(f"{s}\t{ORIG}/{s}\tmust\tMISSING_IN_RERUN\tread (via numbers_map.tsv) by similarity_contact_numbers.py\t\n")
from collections import Counter
c = Counter((r[2], r[3]) for r in rows)
log(f"compared {len(rows)} files: " + "; ".join(f"{k[0]} {k[1]} {v}" for k, v in sorted(c.items())))
log(f"must files that differ (including real rows of error-rate tables): {nmust_bad}; files the numbers script needs that the rerun lacks: {len(miss)}")
for r in rows:
    if r[3] == "DIFFERENT": log(f"  {r[2]} DIFFERENT {r[0]} {r[4]} {r[5]}")
sys.exit(1 if nmust_bad or miss else 0)
