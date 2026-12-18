#!/usr/bin/env python3
"""Genome-wide identity margins of the pedigree scan (referee 1, major point 2).

For every scored 2 kb window of a transmitted haplotype, margin = identity of the best same-chromosome parental window
(either parental haplotype of that chromosome, the scan's same_chrom class winner) minus identity of the best window on any
other parental chromosome (interchrom class winner), both IMPG estimated.identity from the scan's class-winner tables. No
alignment is rerun. Margin < 0 means a non-homologous parental sequence is closer than the homolog (what the scan calls).

usage: margins.py IN_DIR REPO_DATA_DIR OUT_DIR
IN_DIR holds local copies of the moosefs inputs (sources and md5 in OUT_DIR/margins_inputs.tsv, written by this script).
Out: margins_summary.tsv, margins_items.tsv, margins_hist.tsv, margins_inputs.tsv, margins.log (stdout).
"""
import bisect, csv, gzip, hashlib, math, os, sys
from collections import defaultdict
from datetime import datetime
from importlib import util

IN, DATA, OUT = sys.argv[1:4]
PLOTTER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../submission/scripts/figures/fig5_ribbon_plotter.py")
MF = "/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131"
V132_PREFIX = os.environ.get("MARGINS_V132_PREFIX", "")  # e.g. "cenfix/own/": the v1.3.2 class winners, depth reports and runs of that root
REL131_PREFIX = os.environ.get("MARGINS_REL131_PREFIX", "")  # e.g. "cenfix/rel131_own/": the same for the released v1.3.1 scan
ACRO = {"chr13", "chr14", "chr15", "chr21", "chr22"}
SUBTEL = 500_000
QS = (0.001, 0.01, 0.05, 0.5)
HIST_S, HIST_N = 0.001, 64  # histogram bins equally spaced in asinh(margin / HIST_S) over [-1, 1]
# PAN028 maternal copy per chromosome, as the v1.3.2 scan built its query (fig5_inputs_final.sbatch --kid-h2, v132/inputs/names.tsv);
# the submission scan (inputs_v11, build_inputs.sh) used haplotype 1 for every chromosome.
KID_H2 = {"chr1", "chr3", "chr4", "chr5", "chr7", "chr9", "chr12", "chr14", "chr15", "chr18", "chr21", "chr22", "chrX"}
# PAR1 end (0-based, exclusive) on each query chrX: the last 2 kb of CHM13 PAR1 (chrX:2,392,411-2,394,410) mapped with minimap2 -x asm5
PAR1 = {("v132", "PAN027#1#chrX"): 2444155, ("v132", "PAN027#2#chrX"): 2424524, ("v132", "PAN028#1#chrX"): 2445046,
        ("rel131", "PAN027#2#chrX"): 2424375,
        ("v11", "PAN027#1#chrX"): 2443870, ("v11", "PAN027#2#chrX"): 2424375, ("v11", "PAN028#1#chrX"): 2412012}
TR = {"pat": ("PAN027pat_vs_PAN011_joint", "PAN027 paternal vs PAN011 (grandfather)"),
      "mat": ("PAN027mat_vs_PAN010_joint", "PAN027 maternal vs PAN010 (grandmother)"),
      "kid": ("PAN028mat_vs_PAN027_joint", "PAN028 maternal vs PAN027 (mother)")}
# state, transmission, class winners, query fai, depth report or None, active HOR bed, runs table or None (None: runs recomputed)
SETS = []
for t in ("pat", "mat", "kid"):
    c = TR[t][0]; s = "PAN028" if t == "kid" else "PAN027"
    SETS.append(("v132", t, f"{IN}/v132_{c}.cw.tsv.gz", f"{IN}/v132.{c}.query.fa.fai", f"{IN}/v132_{c}.depth_report.tsv.gz",
                 f"{IN}/{s}.v132.active_hor.bed", f"{IN}/v132_{t}.runs.tsv"))
SETS.append(("rel131", "pat", f"{IN}/rel131_{TR['pat'][0]}.cw.tsv.gz", f"{IN}/v131.{TR['pat'][0]}.query.fa.fai",
             f"{IN}/rel131_{TR['pat'][0]}.depth_report.tsv.gz", f"{IN}/PAN027.v131.censat.bed", f"{IN}/rel131_pat.runs.tsv"))
for t in ("pat", "mat", "kid"):
    c = TR[t][0]; s = "PAN028" if t == "kid" else "PAN027"
    SETS.append(("v11", t, f"{DATA}/fig5_{c}.class_winners.impg_similarity.tsv.gz", f"{DATA}/fig5_{c}.query.fa.fai", None,
                 f"{IN}/{s}.v11.active_hor.bed", None))
def origin(p):  # moosefs source of each local copy (copied with scp, depth reports with gzip -c)
    b = os.path.basename(p); st, rest = b.split("_", 1) if b.startswith(("v132_", "rel131_")) else (b.split(".", 1)[0], b.split(".", 1)[1])
    run = f"{REL131_PREFIX}n18_rel131/pat" if st in ("rel131", "v131") else None
    for t, (c, _) in TR.items():
        if c in b: run = run or f"{V132_PREFIX}n18/{t}"
    if b.endswith(".cw.tsv.gz"): return f"{MF}/v132/{run}/outputs/{rest[:-10]}.class_winners.impg_similarity.tsv.gz"
    if b.endswith(".depth_report.tsv.gz"): return f"{MF}/v132/{run}/summaries/{rest[:-3]}"
    if b.endswith(".runs.tsv"):
        t = rest.split(".")[0]; return f"{MF}/v132/{REL131_PREFIX + 'runs_rel131' if st == 'rel131' else V132_PREFIX + 'runs'}/{t}/{TR[t][0]}.whole_genome_ribbon_runs.tsv"
    if b.endswith(".query.fa.fai"):
        return p if p.startswith(DATA) else f"{MF}/{ {'v132': 'v132/inputs', 'v131': 'inputs_v131', 'v11': 'inputs_v11'}[st] }/{rest}"
    if b.endswith(".bed"):
        s, v = b.split(".")[:2]; return f"{MF}/annot_{ {'v132': 'v132', 'v131': 'v131b', 'v11': 'v11'}[v] }/{s}.polished." + ("diploid.cenSat.bed" if "censat" in b else "cenSat.active_hor.bed")
    return p
# Candidate tracts of the submission scan (v1.1, data/fig5_*), lifted to v1.3.1 and v1.3.2 by mapping the v1.1 tract sequence
# (minimap2 -x asm5) to the last 1 Mb of the same query chromosome; 0-based half-open.
CAND = [
    ("chr9q_tract", "pat", {"v11": ("PAN027#2#chr9", 136168000, 136188000), "rel131": ("PAN027#2#chr9", 136175731, 136195731),
                            "v132": ("PAN027#2#chr9", 136175664, 136195664)}),
    ("chr5q_tract_12kb", "pat", {"v11": ("PAN027#2#chr5", 182010000, 182022000), "rel131": ("PAN027#2#chr5", 182010019, 182022019),
                                 "v132": ("PAN027#2#chr5", 182009975, 182021975)}),
    ("chr5q_tract_28kb", "pat", {"v11": ("PAN027#2#chr5", 182052000, 182080000), "rel131": ("PAN027#2#chr5", 182052019, 182080019),
                                 "v132": ("PAN027#2#chr5", 182051975, 182079975)}),
    # submission kid tract lies on PAN028 haplotype 1 chr5 = her paternal copy; on v1.3.2 the scanned (maternal) chr5 does not carry
    # the sequence, so the v1.3.2 row is the same distance from the chr5q telomere (44,583-74,583 bp) on the maternal copy
    ("chr5q_tract_kid_30kb", "kid", {"v11": ("PAN028#1#chr5", 183044000, 183074000), "v132": ("PAN028#1#chr5", 183320419, 183350419)}),
    ("chr21p_chr4_kid_40kb", "kid", {"v11": ("PAN028#1#chr21", 6276000, 6316000)}),
]


def log(*a):
    print(f"[{datetime.now().astimezone().isoformat(timespec='seconds')}]", *a, flush=True)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def quant(sorted_v, q):  # linear interpolation (numpy default)
    if not sorted_v: return float("nan")
    x = q * (len(sorted_v) - 1); i = int(x); f = x - i
    return sorted_v[i] if i + 1 >= len(sorted_v) else sorted_v[i] * (1 - f) + sorted_v[i + 1] * f


def first_hor(path, state, trans):
    """first active-HOR start per scan query contig name"""
    out = {}
    for l in open(path):
        x = l.split("\t")
        if not x[3].startswith("active_hor"): continue
        s, chrom, hap = x[0].split(".")
        if s == "PAN027": q = f"PAN027#{1 if hap == 'maternal' else 2}#{chrom}"
        else:
            want = ("haplotype2" if chrom in KID_H2 else "haplotype1") if state != "v11" else "haplotype1"
            if hap != want: continue
            q = f"PAN028#1#{chrom}"
        out[q] = min(out.get(q, 1 << 40), int(x[1]))
    return out


spec = util.spec_from_file_location("fig5p", PLOTTER); P = util.module_from_spec(spec); sys.modules["fig5p"] = P; spec.loader.exec_module(P)
log("start; IN", IN, "DATA", DATA, "OUT", OUT, "plotter", os.path.abspath(PLOTTER), "md5", md5(PLOTTER))
log(f"parameters: margin = same_chrom estimated.identity - interchrom estimated.identity; subtelomeric = window inside {SUBTEL} bp of a contig end;"
    " acrocentric short arm = chr13/14/15/21/22 window ending before the first active-HOR base; PAR1 = chrX window ending at or before the"
    f" mapped CHM13 PAR1 end; quantiles {QS} (linear interpolation) over windows with both class winners; histogram {HIST_N} bins equally spaced in asinh(margin / {HIST_S}) over [-1, 1]")
os.makedirs(OUT, exist_ok=True)
inputs = []; summary = []; items = []; hist = []
for state, trans, cw, fai, dep, hor, runs_tsv in SETS:
    log(f"== {state} {trans}: {cw}")
    for p in (cw, fai, dep, hor, runs_tsv):
        if p: inputs.append((state, trans, p, origin(p), md5(p)))
    L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
    H = first_hor(hor, state, trans)
    miss = [q for q in L if q.split("#")[2] in ACRO and q not in H]
    if miss: sys.exit(f"ERROR no active HOR for acrocentric contigs {miss}")
    xq = [q for q in L if q.endswith("#chrX")]
    if [q for q in xq if (state, q) not in PAR1]: sys.exit(f"ERROR no PAR1 end for {xq} in {state}")
    log(f"query contigs {len(L)}, total bp {sum(L.values())}; acrocentric first active HOR: " + ", ".join(f"{q.split('#')[2]} {H[q]}" for q in L if q.split('#')[2] in ACRO)
        + "; PAR1 end " + ", ".join(f"{q} {PAR1[(state, q)]}" for q in xq))
    # per-window class winners
    W = defaultdict(dict); nrow = 0
    with gzip.open(cw, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            nrow += 1; k = (r["chrom"], int(r["start"]), int(r["end"]))
            if r["winner_class"] in W[k]: sys.exit(f"ERROR two {r['winner_class']} rows for {k}")
            W[k][r["winner_class"]] = (float(r["estimated.identity"]), r["other_chrom"])
    log(f"class-winner rows {nrow}, windows {len(W)}")
    # all 2 kb tiles and the scan's depth decision
    dec = {}
    if dep:
        with gzip.open(dep, "rt") as f:
            next(f)
            for l in f:
                x = l.rstrip("\n").split("\t"); dec[(x[0], int(x[1]), int(x[2]))] = x[5]
        notkeep = [k for k in W if dec.get(k) != "keep"]
        if notkeep: sys.exit(f"ERROR {len(notkeep)} class-winner windows not kept by the depth filter, e.g. {notkeep[:3]}")
    def regions(q, s, e):
        c = q.split("#")[2]; out = ["all"]
        if s < SUBTEL or e > L[q] - SUBTEL: out.append("subtel500")
        if c in ACRO and e <= H[q]: out.append("acro_p")
        if c == "chrX" and e <= PAR1[(state, q)]: out.append("PAR1")
        return out
    tiles = defaultdict(lambda: defaultdict(int))
    for q, n in L.items():
        for s in range(0, n, 2000):
            e = min(s + 2000, n); d = dec.get((q, s, e), "keep" if not dep else None)
            if d is None: sys.exit(f"ERROR tile {q}:{s}-{e} missing from depth report")
            for g in regions(q, s, e): tiles[g]["tiles"] += 1; tiles[g][d] += 1
    M = {}; vals = defaultdict(list); cnt = defaultdict(lambda: defaultdict(int))
    for k, d in W.items():
        rg = regions(*k)
        for g in rg: cnt[g]["scored"] += 1
        if "same_chrom" not in d:
            for g in rg: cnt[g]["no_homolog_aln"] += 1; cnt[g]["no_homolog_aln_inter95"] += d["interchrom"][0] >= 0.95
            continue
        if "interchrom" not in d:
            for g in rg: cnt[g]["no_nonhom_row"] += 1
            continue
        m = d["same_chrom"][0] - d["interchrom"][0]; M[k] = m
        for g in rg: vals[g].append(m)
    # runs of the scan: recomputed from the class winners with the unchanged plotter, checked against the published runs table
    runs = P.high_confidence_runs(P.group_runs(P.read_segments(P.Path(cw))))
    if runs_tsv:
        pub = [(r["query_chrom"], int(r["query_start"]), int(r["query_end"]), r["target_chrom"], r["donor_haplotype"])
               for r in csv.DictReader(open(runs_tsv), delimiter="\t")]
        mine = [(r.query_chrom, r.query_start, r.query_end, r.target_chrom, r.donor_haplotype) for r in runs]
        if sorted(pub) != sorted(mine): sys.exit(f"ERROR recomputed runs differ from {runs_tsv}: {len(mine)} vs {len(pub)}")
        log(f"runs recomputed = published table: {len(runs)}")
    else:
        log(f"runs recomputed (no published table for this state): {len(runs)}")
    inrun = set()
    for r in runs:
        for s in range(r.query_start, r.query_end, 2000): inrun.add((r.query_seq, s, s + 2000))
    for k, m in M.items():
        if m < 0:
            for g in regions(*k): cnt[g]["neg_in_run"] += k in inrun
    allv = sorted(vals["all"])
    for g in ("all", "subtel500", "acro_p", "PAR1"):
        v = sorted(vals[g]); n = len(v); neg = bisect.bisect_left(v, 0.0); zero = bisect.bisect_right(v, 0.0) - neg; t = tiles[g]
        nonc = t["tiles"] - t["centromere"]
        summary.append([state, trans, TR[trans][1], g, t["tiles"], t["centromere"] if dep else "NA", t["below_min_depth"] if dep else "NA",
                        cnt[g]["scored"], cnt[g]["no_homolog_aln"], cnt[g]["no_homolog_aln_inter95"], cnt[g]["no_nonhom_row"], n]
                       + [f"{quant(v, q):.4f}" for q in QS] + [neg, zero, f"{neg / n:.5f}" if n else "NA",
                       f"{neg / nonc:.6f}" if dep and nonc else "NA", cnt[g]["neg_in_run"]])
        log(f"{g}: tiles {t['tiles']}, scored {cnt[g]['scored']}, both classes {n}, margin<0 {neg} ({neg / max(n, 1):.4%}), in called runs {cnt[g]['neg_in_run']}")
    def item(name, kind, q, s, e, pub=None):
        ks = [k for k in M if k[0] == q and min(k[2], e) - max(k[1], s) >= 1000]
        unscored = sum(1 for x in range(s - s % 2000, e, 2000) if min(x + 2000, e) - max(x, s) >= 1000 and (q, x, min(x + 2000, L[q])) not in W)
        if not ks:
            items.append([state, trans, kind, name, f"{q}:{s}-{e}", 0, unscored] + ["NA"] * 7 + [pub or ""]); return
        sm = sum(W[k]["same_chrom"][0] for k in ks) / len(ks); im = sum(W[k]["interchrom"][0] for k in ks) / len(ks)
        mm = sm - im + 0.0; mn = min(M[k] for k in ks) + 0.0
        donors = ",".join(sorted({W[k]["interchrom"][1] for k in ks}))
        items.append([state, trans, kind, name, f"{q}:{s}-{e}", len(ks), unscored, f"{sm:.6f}", f"{im:.6f}", f"{mm:.6f}", f"{mn:.6f}",
                      bisect.bisect_right(allv, mm), f"{100 * bisect.bisect_right(allv, mm) / len(allv):.4f}", donors, pub or ""])
    for r in runs:
        item(r.run_id, f"run_{r.category}", r.query_seq, r.query_start, r.query_end,
             f"run mean same {r.mean_same_identity:.6f} inter {r.mean_inter_identity:.6f} donor {r.target_chrom} {r.donor_haplotype}")
    for name, t, D in CAND:
        if t == trans and state in D: item(name, "candidate", *D[state])
    T = math.asinh(1 / HIST_S); edges = [HIST_S * math.sinh(-T + 2 * T * i / HIST_N) for i in range(HIST_N + 1)]; edges[-1] = 1.0 + 1e-9
    for lo, hi in zip(edges, edges[1:]):
        hist.append([state, trans, f"{lo:.7f}", f"{hi:.7f}", bisect.bisect_left(allv, hi) - bisect.bisect_left(allv, lo)])
    if sum(r[4] for r in hist if r[:2] == [state, trans]) != len(allv): sys.exit("ERROR histogram does not hold every window")

hdr = ["state", "transmission", "label", "region", "tiles_2kb", "dropped_centromere_mask", "dropped_no_nonhomologous_alignment", "scored",
       "scored_no_homologous_alignment", "of_which_nonhomologous_ge_0.95", "scored_no_nonhomologous_row", "windows_with_margin",
       "q0.1pct", "q1pct", "q5pct", "q50pct", "n_margin_lt_0", "n_margin_eq_0", "frac_margin_lt_0_of_windows_with_margin", "frac_margin_lt_0_of_noncentromere_tiles",
       "n_margin_lt_0_in_called_runs"]
with open(f"{OUT}/margins_summary.tsv", "w") as f: f.write("\t".join(hdr) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in summary))
hdr = ["state", "transmission", "kind", "item", "interval", "windows_scored", "windows_not_scored", "mean_same_identity", "mean_nonhomologous_identity",
       "margin", "min_window_margin", "rank_windows_le_margin", "rank_percentile", "nonhomologous_chroms", "scan_run_values"]
with open(f"{OUT}/margins_items.tsv", "w") as f: f.write("\t".join(hdr) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in items))
with open(f"{OUT}/margins_hist.tsv", "w") as f: f.write("state\ttransmission\tlo\thi\tn\n" + "".join("\t".join(map(str, r)) + "\n" for r in hist))
with open(f"{OUT}/margins_inputs.tsv", "w") as f:
    f.write("state\ttransmission\tlocal_copy\tsource\tmd5\n" + "".join("\t".join(r) + "\n" for r in inputs))
log(f"wrote {len(summary)} summary rows, {len(items)} item rows, {len(hist)} histogram rows; DONE")
