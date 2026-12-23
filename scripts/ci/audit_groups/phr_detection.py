"""Group phr_detection: how the PHRs are called (Methods "Alignment, implicit pangenome graph and PHR detection" of the paper and
Referee #3 major point 6 of the letter). Every value is computed from the final call w500final33.f773342 (18,794 flanks) and its variants.
Sources (all under data/audit_sources/phr_detection/ unless a path is given, files and origins in MANIFEST.tsv):
  data/all-vs-all.1Mb.p95.id95.len.final33.tsv   final call (md5 3d02045876edcb9d1115eda5a22af8f7, the same bytes as on octopus01)
  caller_runs.log                                command line and count line of the final call and of the six variant calls (identity, count, masks)
  variants.calls.tsv.xz, cnt3_gained.tsv.xz      region of every flank in the six variant calls, partner arms of the PHRs gained with three alignments
  scripts/cladistics/phr_call_threshold_sensitivity.final33.tsv   stop rule, scan limit and chromosome count (re-walk of the per-window table)
  full5mb.vs_w500final33.tsv.xz, HG002_1_chrY_qarm_5Mb.paf.tsv.xz   PHR call on 5 Mb flanks, alignments of the HG002 haplotype 1 Yq flank
  masksat*skip.* partitions, masksatelteskip_lost_windows.tsv.xz, scripts/phr-detection/masked_lost_te_content.final.txt   repeat-masked calls
  chm13v2.0_SD.full.chr4_10_18.bed.xz, data/chm13-annotations.bed, scripts/ci/known_system_recovery.py   PAR2 and segmental-duplication recovery
  data/hprcv2.phr_vs_ambrosini2007.tsv, data/hprcv2.detection_power_grid.tsv, scripts/phr_flank5mb/power/   Ambrosini benchmark, spike-in power
  kmer_call.arms.tsv, kmer_regions.tsv.xz        alignment-free (mash) call, letter only"""
import collections, csv, io, math, re, statistics as st, subprocess, sys, tempfile
from pathlib import Path
from scipy.stats import spearmanr

G = "phr_detection"; D = "data/audit_sources/phr_detection/"; CALLS = "data/all-vs-all.1Mb.p95.id95.len.final33.tsv"
AK = lambda a: (int({"X": 23, "Y": 24}.get(a.removeprefix("chr")[:-1], a.removeprefix("chr")[:-1])), a[-1])  # chr12q -> sort key
def names(arms, order=None):  # "1p, 4q and Xq" from chr1p, chr4q, chrXq
    s = [a.removeprefix("chr") for a in (order or sorted(arms, key=AK))]; return ", ".join(s[:-1]) + " and " + s[-1]
def ari(a, b):  # adjusted Rand index of two item -> group maps on their common items (as scripts/community_rerun/compare_partitions.py)
    com = sorted(set(a) & set(b)); c2 = lambda k: k * (k - 1) / 2; ct = collections.Counter((a[x], b[x]) for x in com)
    si = sum(c2(v) for v in collections.Counter(a[x] for x in com).values()); sj = sum(c2(v) for v in collections.Counter(b[x] for x in com).values())
    e = si * sj / c2(len(com)); return (sum(c2(v) for v in ct.values()) - e) / ((si + sj) / 2 - e)
groups = lambda a: collections.defaultdict(set, {k: {x for x, v in a.items() if v == k} for k in set(a.values())})
def rows(A, p): return A.tsv(p)


def run(A):
    P, L, W = A.PAPER, A.LETTER, A.WORD; both = (P, L); X = A.EXEMPT
    def need(docs, phrase, src):
        for d in docs: A.need(G, d, phrase, src)
    def fact(what, ok, src): A.fact(G, what, ok, src)
    comma = lambda n: f"{n:,}"; pct1 = lambda x: f"{x:.1f}".removesuffix(".0")
    # ---- final call, parameters of the caller, wfmash and impg
    calls = A.tsv(CALLS); N = len(calls); seqs = [r["seq"] for r in calls]
    arm = {r["seq"]: r["self_chr"] + r["arm"][0] for r in calls}; flen = {r["seq"]: None if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"]) for r in calls}
    fact("the arm of every flank in the call table is the arm in its name", all(re.search(rf"_{arm[s][:-1]}_{arm[s][-1]}arm$", s) for s in seqs), CALLS)
    phr = [s for s in seqs if flen[s]]; NP = len(phr); ARMS = {arm[s] for s in phr}; per_arm = collections.Counter(arm[s] for s in phr)
    LOG = D + "caller_runs.log"; g = lambda rx, cast=str: A.grab(LOG, rx, cast)
    win, step, mx, ol = g(r"--window (\d+) --step", int), g(r"--step (\d+) --max", int), g(r"--max (\d+) --min-identity", int), g(r"--min-output-length (\d+)", int)
    pid, chrs, cnt, stop = g(r"--min-identity ([\d.]+) --min-output-length", float), g(r"--min-diff-chrs (\d+)", int), g(r"--min-count (\d+) --min-consecutive-stop", int), g(r"--min-consecutive-stop (\d+)", int)
    P95 = round(100 * pid); wf_p = A.grab("scripts/community/flank5mb_wfmash_split.sbatch", r"\$WF -p (\d+)", int); F = A.grab("scripts/phr_flank5mb/final33/submit_allF001.sh", r'--extra "-F ([\d.]+)"')
    wver = A.grab(D + "wfmash_help.txt", r"^v([\d.]+)-\d+-g[0-9a-f]+$"); fdef = A.grab(D + "wfmash_help.txt", r"filter minimizers occurring > FLOAT of total \[([\d.]+)\]")
    iv, ic = A.grab(LOG, r"impg-([\d.]+)-1\.[0-9a-f]+/bin/impg"), A.grab(LOG, r"impg-[\d.]+-1\.([0-9a-f]+)/bin/impg")
    fact("wfmash -p and the caller identity are the same threshold", wf_p == P95, "scripts/community/flank5mb_wfmash_split.sbatch, caller_runs.log")
    need([P], f"flank sequences all-against-all with wfmash v{wver} \\citewfmash at {wf_p}% minimum identity, filtering only minimizers that make up more than {pct1(100 * float(F))}% of the total (\\texttt-F {F} instead of the default {fdef})", "scripts/phr_flank5mb/final33/submit_allF001.sh, wfmash_help.txt")
    need([P], f"We aligned all {comma(N)} flank sequences", CALLS); need([P], f"IMPG v{iv} (commit {ic})", LOG)
    need([P], f"we queried {win // 1000} kb windows in {step // 1000} kb steps, stopping after {W[stop]} consecutive windows failed the detection criteria", LOG)
    need([P], f"returned at least {W[cnt]} alignments from each of at least {W[chrs]} chromosomes, which may include its own", LOG)
    need([P], f"to the last {win // 1000} kb window that contained at least {W[cnt]} alignments from each of at least {W[chrs]} chromosomes, which may include its own, at \\geq {P95}% identity, bridging up to {W[stop - 1]} windows that did not", LOG)
    need([P], f"a PHR in b needs at least {W[cnt]} alignments from each of at least {W[chrs]} chromosomes", LOG)
    fact("the chromosome count of the call is two, so one other chromosome plus the own chromosome can pass a window", chrs == 2, LOG)
    need([L], f"As coded, a window passes with at least {W[cnt]} alignments from each of at least {W[chrs]} chromosomes, and the flank's own chromosome may count but is not required, so {W[cnt]} alignments from {W[chrs - 1]} other chromosome plus the own chromosome can pass a window", LOG)
    need([P], f"at a minimum identity of {P95}% and minimum output length of {ol // 1000} kb", LOG)
    need([P], f"This defined {comma(NP)} PHRs from the {comma(N)} retained flanks ({100 * NP / N:.1f}%)", CALLS)
    # ---- the six variant calls of the caller log and their tables
    runs = {}
    for sec in re.split(r"^### ", A.raw(LOG), flags=re.M)[1:]:
        tag = re.match(r"phr(?:500final33|33(\w+?))\.\d+\.log", sec).group(1) or "final"; cmd = re.search(r"^\+ python3 .*$", sec, re.M).group()
        last = lambda rx: re.findall(rx, cmd)[-1]; skip = "--masked-window skip" in cmd
        runs[tag] = dict(n=int(re.search(r"calls: \d+ sequences, (\d+) with a region", sec).group(1)), ident=float(last(r"--min-identity ([\d.]+)")), count=int(last(r"--min-count (\d+)")),
                         classes=(re.findall(r"--mask-classes (\S+)", cmd) or [None])[0], skip=skip)
    V = collections.defaultdict(dict)
    for r in rows(A, D + "variants.calls.tsv.xz"): V[r["variant"]][r["seq"]] = None if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])
    fact("the log and the call table of the final run agree on the PHR count", runs["final"]["n"] == NP, LOG)
    for t, d in V.items(): fact(f"variant {t}: the call table has the PHR count of the caller log and the flanks of the final call", sum(x is not None for x in d.values()) == runs[t]["n"] and set(d) == set(seqs), "variants.calls.tsv.xz, " + LOG)
    va = lambda t: {arm[s] for s, x in V[t].items() if x is not None}; vn = lambda t: runs[t]["n"]
    # ---- sensitivity table: stop rule, scan limit, chromosome count
    SENS = "scripts/cladistics/phr_call_threshold_sensitivity.final33.tsv"; sens = A.tsv(SENS); base = next(r for r in sens if r["variant"] == "PUBLISHED_TABLE")
    fact("sensitivity table: baseline row has the flanks, PHRs and arms of the final call", (int(base["n_flanks"]), int(base["n_phrs"]), set(base["arms_bearing_phr"].split(","))) == (N, NP, ARMS), SENS)
    fact("sensitivity table: every row has the flanks of the final call", all(int(r["n_flanks"]) == N for r in sens), SENS)
    fact("sensitivity table: baseline parameters are those of the caller log", (int(base["min_diff_chrs"]), int(base["min_consecutive_stop"]), int(base["max_flank_bp"]), int(base["min_count_alignments_per_chr"]), float(base["min_identity"]), int(base["window_bp"]), int(base["min_output_len_bp"])) == (chrs, stop, mx, cnt, pid, win, ol), SENS)
    sw = lambda v: sorted(((int(r["value"]), int(r["n_phrs"]), int(r["n_arms_bearing_phr_of_48"])) for r in sens if r["variant"] == v), key=lambda x: x[0])
    st_, fl, ch = sw("SWEEP_CONSECUTIVE_STOP"), sw("SWEEP_FLANK_LIMIT"), [x for x in sw("SWEEP_MIN_DIFF_CHRS") if x[0] > chrs]
    fact("every stop rule and every scan limit keeps the arms of the final call, and every scan limit the PHR count", all(a == len(ARMS) for _, _, a in st_ + fl) and all(n == NP for _, n, _ in fl) and st_[-1][1] == NP, SENS)
    fact("the stop rules in the table are those below the stop of the final call", [x[0] for x in st_] == list(range(1, stop)), SENS)
    Q = (3, 6, 15); q = [next(x for x in ch if x[0] == c) for c in Q]  # chromosome counts quoted in the text
    s0, s1, s2 = st_
    stop_txt = f"Stopping after {W[s0[0]]}, {W[s1[0]]} or {W[s2[0]]} failed windows gives {comma(s0[1])}, {comma(s1[1])} and {comma(s2[1])} PHRs"
    need([P], f"{stop_txt}, and limiting the inward scan to {fl[0][0] // 1000}-{fl[-1][0] // 1000} kb gives {comma(fl[0][1])}, all on the same {len(ARMS)} arms", SENS)
    need([L], f"{stop_txt}, all on the same {len(ARMS)} arms", SENS); need([L], f"Limiting the inward scan to {fl[0][0] // 1000} to {fl[-1][0] // 1000} kb gives {comma(fl[0][1])} PHRs on the same {len(ARMS)} arms", SENS)
    chs = f"{Q[0]}, {Q[1]} or {Q[2]} chromosomes per window"; res = f"leaves {q[0][2]}, {q[1][2]} and {q[2][2]} arms ({comma(q[0][1])}, {comma(q[1][1])} and {comma(q[2][1])} PHRs)"
    need([P], f"Requiring {chs} instead of {chrs} {res}", SENS); need([L], f"Requiring {chs} {res}", SENS); need([L], f"At least {W[chrs]} chromosomes.", LOG)
    need([L], f"The {mx // 1000} kb flank.", LOG); need([L], f"{W[stop].capitalize()} consecutive failed windows.", LOG)
    # ---- identity variants (97 and 99%)
    ids = sorted((t for t in V if t.startswith("id")), key=lambda t: runs[t]["ident"]); fact("two identity variants, each with a single raised identity", len(ids) == 2 and all(runs[t]["ident"] > pid for t in ids), LOG)
    i1, i2 = (round(100 * runs[t]["ident"]) for t in ids); a1, a2 = (len(va(t)) for t in ids); n1, n2 = (vn(t) for t in ids); t2 = ids[1]
    rem = collections.Counter(arm[s] for s in phr if V[t2][s] is None); lost_arms = ARMS - va(t2); a7 = "chr7q"
    fact(f"{t2}: 7q is the only arm without a PHR and every 7q PHR of the final call is lost", lost_arms == {a7} and rem[a7] == per_arm[a7], "variants.calls.tsv.xz")
    top = [a for a, _ in rem.most_common(4)]; fact(f"{t2}: the four arms with most PHRs removed are 7q, 12q, 13q and 17p", sorted(top) == sorted(["chr7q", "chr12q", "chr13q", "chr17p"]), "variants.calls.tsv.xz")
    need([P], f"On the {comma(N)} flanks, raising the identity from {P95}% to {i1}% or {i2}% gives {comma(n1)} and {comma(n2)} PHRs ({comma(NP)} at {P95}%) on {a1} and {a2} arms, the {i2}% call losing the {rem[a7]} PHRs of 7q", "variants.calls.tsv.xz, " + LOG)
    need([L], f"On the {comma(N)} flanks of the final set, raising the identity to {i1}% or {i2}% gives {comma(n1)} and {comma(n2)} PHRs ({comma(NP)} at {P95}%), on {a1} and {a2} arms", "variants.calls.tsv.xz, " + LOG)
    need([L], f"The {i2}% call loses the {rem[a7]} PHRs of 7q and shortens or removes PHRs on 12q ({rem['chr12q']} removed), 13q ({rem['chr13q']}) and 17p ({rem['chr17p']}), so these ends share sequence at {P95} to {i2}% identity", "variants.calls.tsv.xz")
    need([L], f"The {P95}% identity.", LOG); need([L], f"The alignments hold no record below {wf_p}% identity, so we cannot lower it", "scripts/community/flank5mb_wfmash_split.sbatch"); need([P], f"The alignments hold no record below {wf_p}% identity.", "scripts/community/flank5mb_wfmash_split.sbatch")
    WS = D + "window_size.tsv"; wz = {r["variant"]: r for r in A.tsv(WS)}; wf = wz.pop("final"); short = wz.pop("win2500len3000c96"); wv = sorted(wz.values(), key=lambda r: int(r["window_bp"])); w0, wb = wv[0], wv[1:]; wk = lambda r, k: f"{float(r[k]) / 1000:g}"
    fact("window sizes: the final row is the final call (flanks, PHRs, arms, median length) and every other rule is unchanged, except the minimum alignment length of the smallest window", (int(wf["flanks"]), int(wf["phrs"]), int(wf["arms"]), float(wf["median_phr_bp"])) == (N, NP, len(ARMS), st.median(x for x in flen.values() if x)) and all(all(r[k] == wf[k] for k in ("flanks", "stop", "min_count", "min_diff_chrs", "min_identity")) and r["step_bp"] == r["window_bp"] for r in wv) and all(r["min_output_len_bp"] == wf["min_output_len_bp"] for r in wb) and int(w0["min_output_len_bp"]) < int(wf["min_output_len_bp"]), WS)
    fact("window sizes: with the minimum alignment length of the final call the smallest window is shorter than that minimum and loses PHRs", int(short["window_bp"]) == int(w0["window_bp"]) < int(short["min_output_len_bp"]) and int(short["phrs"]) < int(wf["phrs"]), WS)
    fact("window sizes: every size adds the same single arm and loses none, the larger sizes in their first window and with the same partner", all(int(r["arms"]) == len(ARMS) + 1 and r["arms_added"] == w0["arms_added"] and r["arms_lost"] == "none" for r in wv) and all(r["added_most_common_interval"] == f"0-{r['window_bp']}" and r["added_phrs"] == wb[0]["added_phrs"] == r["added_with_that_interval"] == r["added_with_that_partner"] and r["added_most_common_partner"] == wb[0]["added_most_common_partner"] for r in wb), WS)
    fact("window sizes: the median length grows with the window", [float(r["median_phr_bp"]) for r in sorted(wv + [wf], key=lambda r: int(r["window_bp"]))] == sorted(float(r["median_phr_bp"]) for r in wv + [wf]), WS)
    sa = lambda a: a.removeprefix("chr"); need(both, f"Windows of {wk(wb[0], 'window_bp')}, {wk(wb[1], 'window_bp')} and {wk(wb[2], 'window_bp')} kb give {comma(int(wb[0]['phrs']))}, {comma(int(wb[1]['phrs']))} and {comma(int(wb[2]['phrs']))} PHRs, and windows of {wk(w0, 'window_bp')} kb, run with a minimum output length of {wk(w0, 'min_output_len_bp')} kb because {wk(wf, 'min_output_len_bp')} kb is longer than the window, give {comma(int(w0['phrs']))}, the scan always stopping after {W[int(wf['stop'])]} failed windows ({int(wf['stop']) * int(w0['window_bp']) // 1000} kb with the smallest windows, {int(wf['stop']) * int(wb[-1]['window_bp']) // 1000} kb with the largest). The median PHR length goes from {wk(w0, 'median_phr_bp')} kb with the smallest windows to {wk(wb[-1], 'median_phr_bp')} kb with the largest ({wk(wf, 'median_phr_bp')} kb in the final call). All {W[len(wv)]} sizes add one arm, {sa(w0['arms_added'])}, on {W[int(wb[0]['added_phrs'])]} flanks (first window, shared with {sa(wb[0]['added_most_common_partner'])}) or, at {wk(w0, 'window_bp')} kb, on {w0['added_phrs']} flanks (first {float(w0['added_most_common_interval'].split('-')[1]) / 1000:g} kb in {w0['added_with_that_interval']} of them, shared with {sa(w0['added_most_common_partner'])} in {w0['added_with_that_partner']})", WS)
    need([L], f"Windows of {wk(wb[0], 'window_bp')}, {wk(wb[1], 'window_bp')} and {wk(wb[2], 'window_bp')} kb give {comma(int(wb[0]['phrs']))}, {comma(int(wb[1]['phrs']))} and {comma(int(wb[2]['phrs']))} PHRs, against {comma(NP)} with {win // 1000} kb, and windows of {wk(w0, 'window_bp')} kb, run with a minimum output length of {wk(w0, 'min_output_len_bp')} kb because {wk(wf, 'min_output_len_bp')} kb is longer than the window, give {comma(int(w0['phrs']))}.", WS)
    need([L], f"- Window of {win // 1000} kb.", LOG); need([L], "where we did not change the analysis as asked (the comparison of meiotic stages) we say why", LOG)
    # ---- alignment count (10 and 3)
    cs = sorted((t for t in V if t.startswith("cnt")), key=lambda t: runs[t]["count"]); c3, c10 = (runs[t]["count"] for t in cs); t3 = cs[0]
    fact("two count variants, one below and one above the five alignments of the final call", c3 < cnt < c10, LOG)
    gain = rows(A, D + "cnt3_gained.tsv.xz"); gl = {(int(r["region_end"]) - int(r["region_start"])) // 1000 for r in gain}; gp = {a for r in gain for a in r["arms_involved"].split(",")} - {arm[gain[0]["seq"]]}
    fact("count 3: the gained PHRs are all the PHRs absent from the final call, all on 5p, 10 kb long, with partner arm 11p, and none is lost", len(gain) == vn(t3) - NP == sum(1 for s in seqs if V[t3][s] is not None and not flen[s]) and {r["self_chr"] + r["arm"][0] for r in gain} == {"chr5p"} and len(gl) == 1 and gp == {"chr11p"} and all(V[t3][s] is not None for s in phr), "cnt3_gained.tsv.xz, variants.calls.tsv.xz")
    cnt_txt = f"gives {comma(vn(cs[1]))} PHRs on the same {len(va(cs[1]))} arms, and requiring {c3} gives {comma(vn(t3))}, the {len(gain)} additional PHRs being {next(iter(gl))} kb on 5p, shared with {next(iter(gp)).removeprefix('chr')}"
    need([P], f"Requiring {c10} alignments per chromosome instead of {cnt} {cnt_txt}", "variants.calls.tsv.xz, cnt3_gained.tsv.xz"); need([L], f"Requiring {c10} alignments instead of {cnt} {cnt_txt}", "variants.calls.tsv.xz, cnt3_gained.tsv.xz")
    need([L], f"{W[cnt].capitalize()} alignments per chromosome.", LOG)
    # ---- how many thresholds change the arm count
    c1 = min(sw("SWEEP_MIN_DIFF_CHRS")); fact("the chromosome sweep has one value below the baseline", c1[0] < chrs and sum(x[0] < chrs for x in sw("SWEEP_MIN_DIFF_CHRS")) == 1, SENS)
    need([L], f"Requiring {W[c1[0]]} chromosome, which the flank's own chromosome satisfies, gives a PHR on {comma(c1[1])} flanks and on all {c1[2]} arms", SENS)
    exc = [k for k, a in (("stop rule", [x[2] for x in st_]), ("scan limit", [x[2] for x in fl]), ("chromosomes", [x[2] for x in ch]), ("identity", [len(va(t)) for t in ids]), ("count", [len(va(t)) for t in cs]), ("window", [int(r["arms"]) for r in wv])) if any(x != len(ARMS) for x in a)]
    fact("the thresholds that change the arm count are the chromosome count, the identity, the alignment count and the window size", exc == ["chromosomes", "identity", "count", "window"], SENS + ", variants.calls.tsv.xz, " + WS)
    need([L], f"The arm count therefore stays at {len(ARMS)} under every threshold we varied except {W[len(exc)]}, the number of chromosomes required per window ({min(x[2] for x in ch)} to {max(x[2] for x in ch)} arms when we require {W[min(x[0] for x in ch)]} or more, {c1[2]} when we require {W[c1[0]]}), a {i2}% identity ({a2} arms, 7q lost), {W[c3]} alignments per chromosome ({len(va(t3))} arms, {len(gain)} PHRs of {next(iter(gl))} kb on 5p) and the window size ({w0['arms']} arms with each of the {W[len(wv)]} other sizes, {sa(w0['arms_added'])} added)", SENS + ", variants.calls.tsv.xz, " + WS)
    # ---- 5 Mb flanks
    fm = rows(A, D + "full5mb.vs_w500final33.tsv.xz"); fact("5 Mb call: the flanks and the PHR lengths of the final call", len(fm) == N and {r["seq500"] for r in fm} == set(seqs) and all(int(r["len_paper"]) == (flen[r["seq500"]] or 0) for r in fm), D + "full5mb.vs_w500final33.tsv.xz")
    fb = max(int(r["flank_bp"]) for r in fm); short = sum(int(r["flank_bp"]) < fb for r in fm); same = sum(r["len_replay500"] == r["len_paper"] for r in fm); a5 = {r["arm"] for r in fm if int(r["len_5mb"]) > 0}
    fact("5 Mb call: the arms with a PHR are those of the final call", a5 == ARMS, D + "full5mb.vs_w500final33.tsv.xz"); fact("5 Mb call: the log line of the comparison gives the same number of unchanged flanks", A.grab(D + "full5mb.vs_w500final33.txt", r"same (\d+), longer", int) == same, D + "full5mb.vs_w500final33.txt")
    L5 = collections.defaultdict(list)
    for r in fm: L5[r["arm"]].append(int(r["len_5mb"]))
    over = {a for a, v in L5.items() if max(v) > mx}; acro = {f"chr{c}p" for c in (13, 14, 15, 21, 22)}; xy = {"chrXp", "chrYp"}; oth = over - acro - xy
    fact("5 Mb call: PHRs pass 500 kb only on the five acrocentric short arms, Xp, Yp and three other arms", over == acro | xy | oth and acro | xy <= over and len(oth) == 3, D + "full5mb.vs_w500final33.tsv.xz")
    om = max(max(L5[a]) for a in oth) // 1000
    need([P], f"on the {fb // 10 ** 6} Mb next to each telomere (the whole contig for {short} shorter ends) leaves the PHR length within the first {mx // 1000} kb unchanged for {comma(same)} of the {comma(N)} flanks ({100 * same / N:.1f}%), on the same {len(a5)} arms", D + "full5mb.vs_w500final33.tsv.xz")
    need([P], f"carries PHRs past {mx // 1000} kb only on the acrocentric short arms, on Xp and Yp and on {W[len(oth)]} other arms ({names(oth)}), which stop by {om} kb", D + "full5mb.vs_w500final33.tsv.xz")
    need([L], f"extending the flank to {fb // 10 ** 6} Mb carries PHRs past {mx // 1000} kb only on the acrocentric short arms, on Xp and Yp and on {W[len(oth)]} other arms ({names(oth)}) that stop by {om} kb, with the same {len(a5)} arms", D + "full5mb.vs_w500final33.tsv.xz")
    yq = [r for r in fm if r["arm"] == "chrYq"]; yp, y5 = [int(r["len_paper"]) for r in yq], [int(r["len_5mb"]) for r in yq]; fact("5 Mb call: every Yq PHR grows", all(b > a for a, b in zip(yp, y5)), D + "full5mb.vs_w500final33.tsv.xz")
    A.exempt(P, "human satellite 3 (HSat3)", X[1])
    # alignments of one Yq flank (HG002 haplotype 1) against the acrocentric short arms, in the stretch that the 5 Mb call added
    pf = rows(A, D + "HG002_1_chrY_qarm_5Mb.paf.tsv.xz"); h = next(r for r in yq if r["seq5"].startswith("HG002#1#chrY:")); tl = int(pf[0]["tlen"]); gl_, gh = tl - int(h["len_5mb"]), tl - int(h["len_paper"])
    hit = [r for r in pf if int(r["tstart"]) < gh and int(r["tend"]) > gl_ and float(r["gi"]) >= pid and re.search(r"_chr(?:13|14|15|21|22)_parm$", r["query"])]
    qlo, qhi = min(int(r["qstart"]) for r in hit), max(int(r["qend"]) for r in hit); fact("HG002 haplotype 1 Yq: the added stretch matches acrocentric short-arm sequence only beyond the 500 kb flank, up to the end of the 5 Mb flank", qlo >= mx and qhi == fb, D + "HG002_1_chrY_qarm_5Mb.paf.tsv.xz")
    need([P], f"the {len(yq)} Yq PHRs grow from {min(yp) // 1000}-{max(yp) // 1000} kb, the extent of PAR2, to {min(y5) // 1000}-{max(y5) // 1000} kb", D + "full5mb.vs_w500final33.tsv.xz")
    need([P], f"carry {math.floor(qlo / 1e6)}-{math.ceil(qhi / 1e6)} Mb from their telomere, outside their {mx // 1000} kb flanks", D + "HG002_1_chrY_qarm_5Mb.paf.tsv.xz")
    # ---- repeat masks (skip rule)
    ms, mt = "masksattelskip", "masksatelteskip"; fact("both masked calls use the skip rule with the minimum output length of the final call, classes sat+tel and sat+tel+te", runs[ms]["skip"] and runs[mt]["skip"] and (runs[ms]["classes"], runs[mt]["classes"]) == ("sat,tel", "sat,tel,te"), LOG)
    need([P], f"an alignment counts only if it keeps {ol // 1000} kb of unmasked sequence, and a window with less than {ol // 1000} kb of unmasked sequence is skipped", LOG)
    fact("sat+tel masking keeps the arms of the final call", va(ms) == ARMS, "variants.calls.tsv.xz")
    need([P], f"Masking satellites, including TAR1, and interstitial telomeric repeats gives {comma(vn(ms))} PHRs on the same {len(va(ms))} arms", "variants.calls.tsv.xz")
    lost = [s for s in phr if V[mt][s] is None]; gained = [s for s in seqs if V[mt][s] is not None and not flen[s]]; lw = rows(A, D + "masksatelteskip_lost_windows.tsv.xz")
    fact("lost-window table: the lost PHRs of the final call", sorted(r["seq"] for r in lw) == sorted(lost), D + "masksatelteskip_lost_windows.tsv.xz"); ga = {arm[s] for s in gained}; fact("sat+tel+te masking: 12q has no PHR left and is the only arm lost", ARMS - va(mt) == {"chr12q"} and va(mt) - ARMS == set(), "variants.calls.tsv.xz")
    need([P], f"Masking transposable elements as well gives {comma(vn(mt))} PHRs on {len(va(mt))} arms ({comma(len(lost))} PHRs lost and {W[len(gained)]} gained, on a {next(iter(ga))} flank)", "variants.calls.tsv.xz")
    TE = "scripts/phr-detection/masked_lost_te_content.final.txt"; te = {a: (int(n), float(m)) for a, n, m in re.findall(r"^lost (chr\w+)\s+n (\d+)\s+TE median ([\d.]+)", A.raw(TE), re.M)}
    lk = A.grab(TE, r"^lost, all\s+n (\d+)", int); kp = A.grab(TE, r"^kept\s+n (\d+)", int); km = A.grab(TE, r"^kept\s+n \d+\s+TE median ([\d.]+)", float)
    lc = collections.Counter(arm[s] for s in lost); big = sorted((a for a in lc if lc[a] >= 100), key=lambda a: -lc[a])
    fact("TE-content log: lost and kept PHRs and the lost PHRs per arm are those of the masked call", lk == len(lost) and kp == NP - len(lost) and all(te[a][0] == lc[a] for a in te) and set(big) <= set(te), TE)
    nz = sum(int(r["tested_windows_inside_final_phr"]) == 0 for r in lw); tm = [te[a][1] for a in big]
    need([P], f"Of the {comma(len(lost))} PHRs lost, {comma(sum(lc[a] for a in big))} lie on {names(big, big)}, where transposable elements cover a median of {100 * min(tm):.0f}-{100 * max(tm):.0f}% of the PHR ({100 * km:.0f}% in the PHRs that remain), and {comma(nz)} of the {comma(len(lost))} keep no window with {ol // 1000} kb of unmasked sequence", TE + ", masksatelteskip_lost_windows.tsv.xz")
    # ---- communities of the masked calls
    ld = lambda p: {r[0]: r[1] for r in list(csv.reader(A.raw(p).splitlines(), delimiter="\t"))[1:] if r}
    FP = D + "final33.arm.arm-leiden.communities.freq754.tsv"; fin = ld(FP); rp = {r["ChromArm"]: r["Community"] for r in A.tsv("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")}
    fact("the 754-seed partition of the repository is the cluster file", rp == fin, FP); fu = ld(D + "final33.arm-upgma.communities.tsv"); su, tu = ld(D + "masksattelskip.arm-upgma.communities.tsv"), ld(D + "masksatelteskip.arm-upgma.communities.tsv")
    sl, tl2 = ld(D + "masksattelskip.arm.arm-leiden.communities.tsv"), ld(D + "masksatelteskip.arm.arm-leiden.communities.tsv")
    us = lambda x: {a[:-1] + "_" + a[-1] for a in x}  # chr10q -> chr10_q, the arm names of the partition files
    fact("the partitions of the final call and of the two masked calls cover the arms that have a PHR in their call", (set(fin), set(sl), set(tl2)) == (us(ARMS), us(va(ms)), us(va(mt))), D)
    same_part = lambda x, y: {frozenset(v) for v in groups(x).values()} == {frozenset(v) for v in groups(y).values()}
    fact("sat+tel masking: UPGMA clusters and arm-level Leiden communities are those of the final call", same_part(su, fu) and same_part(sl, fin), D + "masksattelskip.*")
    need([P], f"UPGMA gives the same {len(groups(su))} clusters, and arm-level Leiden gives our {len(groups(fin))} communities exactly (adjusted Rand index {ari(sl, fin):.2f})", D + "masksattelskip.*, " + FP)
    need([P], f"Leiden gives {len(groups(tl2))} communities on {len(tl2)} arms (adjusted Rand index {ari(tl2, fin):.2f})", D + "masksatelteskip.arm.arm-leiden.communities.tsv, " + FP)
    gf, gt = groups(fin), groups(tl2); un = {k for k, v in gf.items() if any(v == w for w in gt.values())}; mem = lambda c: {a.removeprefix("chr").replace("_", "") for a in c}
    single = {k for k, v in gf.items() if mem(v) in ({"16p"}, {"17p"}, {"4p"})}
    one = lambda a: [mem(v) for v in gt.values() if f"chr{a[:-1]}_{a[-1]}" in v][0]
    fact("TE masking: 13q joins 10p and 18p, 17q, 9p and 7q stand alone, and 12q has no PHR left", one("13q") == {"10p", "13q", "18p"} and one("17q") == {"17q"} and one("9p") == {"9p"} and one("7q") == {"7q"} and "chr12_q" not in tl2, D + "masksatelteskip.arm.arm-leiden.communities.tsv")
    fact("TE masking: the unchanged communities are C1, C3, C7, C8, C11, C12, C14, C15 and the three single-arm communities of 16p, 17p and 4p", un == {"C1", "C3", "C7", "C8", "C11", "C12", "C14", "C15"} | single and len(single) == 3, FP + ", " + D + "masksatelteskip.arm.arm-leiden.communities.tsv")
    # ---- known shared systems: PAR2, 4q/10q, 10p/18p (scripts/ci/known_system_recovery.py on the final call)
    KS = "scripts/ci/known_system_recovery.py"; ann = [l.split("\t") for l in A.raw("data/chm13-annotations.bed").splitlines() if l.split("\t")[3].startswith("PAR")]
    with tempfile.TemporaryDirectory() as t:
        Path(f"{t}/par.bed").write_text("".join("\t".join(x[:3]) + "\n" for x in ann)); Path(f"{t}/sd.bed").write_text(A.raw(D + "chm13v2.0_SD.full.chr4_10_18.bed.xz"))
        out = subprocess.run([sys.executable, str(A.ROOT / KS), str(A.ROOT / CALLS), f"{t}/sd.bed", f"{t}/par.bed"], capture_output=True, text=True, check=True).stdout
    A.log(f"source {KS}: ran, {len(out.splitlines())} lines")
    rec = lambda name: next((int(m.group(2)) / int(m.group(1)) * 100 for l in out.splitlines() if l.startswith(name + "\t") for m in [re.search(r"truth in flank (\d+) bp.*recovered (\d+) bp", l)]))
    sdr = lambda a, b: pct1(round(rec(f"chr{a} SDs with chr{b} (any identity)"), 1))
    need([P], f"Inside the flank, the PHRs cover {pct1(round(rec('PAR2 on Xq (T2T PAR BED)'), 1))}% of PAR2, {sdr('4q', '10q')}% and {sdr('10q', '4q')}% of the duplications that 4q and 10q share with each other, and {sdr('18p', '10p')}% and {sdr('10p', '18p')}% of those that 18p and 10p share", KS + ", " + D + "chm13v2.0_SD.full.chr4_10_18.bed.xz, data/chm13-annotations.bed")
    xq = [flen[s] for s in phr if arm[s] == "chrXq"]; yq_ = [flen[s] for s in phr if arm[s] == "chrYq"]; p2 = next(int(x[2]) - int(x[1]) for x in ann if x[0] == "chrX" and x[3].strip() == "PAR2")
    fact("Xq and Yq PHRs have the same median length separately and together", st.median(xq) == st.median(yq_) == st.median(xq + yq_), CALLS)
    need([P], f"the Xq and Yq PHRs have a median length of {st.median(xq + yq_) / 1000:g} kb, against {p2 / 1000:.1f} kb for PAR2 on CHM13 chrX", CALLS + ", data/chm13-annotations.bed")
    # ---- Ambrosini et al. 2007
    AM = "data/hprcv2.phr_vs_ambrosini2007.tsv"; am = {r["end"]: r for r in A.tsv(AM)}; per = collections.defaultdict(list); chm = {}
    for r in calls:
        e = r["self_chr"].removeprefix("chr") + r["arm"][0]; per[e].append(flen[r["seq"]] or 0)
        if r["seq"].startswith("CHM13#"): chm[e] = flen[r["seq"]] or 0
    ok = True
    for e, r in am.items():
        if e == "Xp_Yp": ok &= r["flanks"] == "0"; continue
        w = [x for x in per[e] if x > 0]; ok &= (int(r["flanks"]), int(r["flanks_with_phr"]), float(r["phr_median_bp"])) == (len(per[e]), len(w), st.median(w) if w else 0) and (r["chm13_phr_bp"] == "NA") == (e not in chm) and (e not in chm or int(r["chm13_phr_bp"]) == chm[e])
    fact("Ambrosini table: flanks, flanks with a PHR, median PHR length and CHM13 PHR length of every end are those of the final call", ok and len(am) == len(per) + 1, AM + ", " + CALLS)
    ends = [e for e, r in am.items() if r["amb_shared_bp_id95"] != "NA" and e not in ("Xp_Yp", "Xp", "Yp")]; fact("Ambrosini table: the PAR1 ends have no shared duplicons", all(am[e]["amb_shared_bp_id95"] == "0" for e in ("Xp_Yp", "Xp", "Yp")), AM)
    sh = lambda e: int(am[e]["amb_shared_bp_id95"]) >= ol; hp = lambda e: int(am[e]["flanks_with_phr"]) > 0
    b_, n_, d_, p_ = ([e for e in ends if sh(e) == x and hp(e) == y] for x, y in ((1, 1), (0, 0), (1, 0), (0, 1))); sk = lambda e: AK("chr" + e)
    fact("Ambrosini: the ends with PHRs but no shared duplicons are 20p, 7q, 12q and 13q", sorted(p_, key=sk) == ["7q", "12q", "13q", "20p"], AM)
    A.exempt(P, "BLAST at \\geq 90% identity on repeat-masked 500 kb subtelomere assemblies", X[5])
    need([P], f"which covers {len(ends)} ends outside PAR1 (including Xq and Yq, which carry PAR2)", AM)
    need([P], f"At \\geq {P95}% identity, {len(b_)} ends carry both duplicons shared with another subtelomere (at least {ol // 1000} kb) and PHRs, {len(n_)} carry neither ({', '.join(sorted(n_, key=sk)[:-1])} and {sorted(n_, key=sk)[-1]}), {'none' if not d_ else len(d_)} carries shared duplicons without PHRs, and {len(p_)} carry PHRs without shared duplicons", AM)
    rho = spearmanr([float(am[e]["amb_extent_id95"]) for e in ends], [float(am[e]["phr_median_bp"]) for e in ends]).statistic
    need([P], f"Across the {len(ends)} ends the extent of the shared duplicons from the telomere correlates with the median PHR length (Spearman ρ = {rho:.2f})", AM)
    # ---- spike-in detection power
    SP = "scripts/phr_flank5mb/power/submit_power.sh"; spt = A.raw(SP); spec = re.findall(r"(chr\d+)_([pq]):(telomere|after_phr)", spt); Ls = [int(x) for x in A.grab(SP, r"for L in ([\d ]+); do").split()]; Ds = A.grab(SP, r"for D in ([\d. ]+); do").split()
    T = A.grab(SP, r"i <= (\d+)", int); donor = A.grab("scripts/phr_flank5mb/power/power_prep.sbatch", r"spike_prep\.sbatch \$O \$ARM chr(\d+_[pq])\b").replace("_", "")
    tel = [c + p for c, p, m in spec if m == "telomere"]; ctl = [c + p for c, p, m in spec if m == "after_phr"]; gr = A.tsv("data/hprcv2.detection_power_grid.tsv")
    fact("power grid: arms, insert lengths, identities and targets of the grid are those of submit_power.sh", {r["arm"].replace("_", "") for r in gr} == set(tel + ctl) and len(gr) == len(spec) * len(Ls) * len(Ds) and {int(r["targets"]) for r in gr} == {T} and {int(r["insert_bp"]) for r in gr} == set(Ls) and {r["identity"] for r in gr} == set(Ds), "data/hprcv2.detection_power_grid.tsv, " + SP)
    fact("power grid: the seven arms with an insert at the telomere have no PHR in the final call and the three controls have PHRs", all(per_arm[a] == 0 for a in tel) and all(per_arm[a] > 0 for a in ctl) and len(ARMS | set(tel)) == 48, SP + ", " + CALLS)
    need([P], f"each of the {W[len(tel)]} arms without PHRs, the {Ls[0] // 1000}, {Ls[1] // 1000} or {Ls[2] // 1000} kb next to the telomere with the sequence next to the {donor} telomere of the same haplotype, carrying the substitutions that give {round(100 * float(Ds[0]))}%, {round(100 * float(Ds[1]))}% or {round(100 * float(Ds[2]))}% identity to it, and repeated the alignment and the call for {T} haplotypes per arm and condition (as controls, the same inserts followed the PHR of {names(ctl)})", SP)
    need([P], f"The spiked calls use only the alignments of the {T} spiked flanks as targets", SP)
    fd = lambda arms, d, frm: [int(r["found"]) for r in gr if r["arm"].replace("_", "") in arms and (d is None or r["identity"] == d) and int(r["insert_bp"]) >= frm]
    f99, f97, f95, fc = fd(tel, Ds[2], Ls[0]), fd(tel, Ds[1], Ls[1]), fd(tel, Ds[0], Ls[1]), fd(ctl, None, Ls[1])
    fact("power grid: 99% finds the insert in two adjacent counts, 97% in one", max(f99) - min(f99) == 1 and len(set(f97)) == 1, "data/hprcv2.detection_power_grid.tsv")
    need([P], f"At {round(100 * float(Ds[2]))}% identity the call found the insert in {min(f99)} or {max(f99)} of {T} haplotypes on each of the {W[len(tel)]} arms from {Ls[0] // 1000} kb, at {round(100 * float(Ds[1]))}% in {f97[0]} of {T} from {Ls[1] // 1000} kb, and at {round(100 * float(Ds[0]))}% in {min(f95)} to {max(f95)} of {T} from {Ls[1] // 1000} kb", "data/hprcv2.detection_power_grid.tsv")
    need([P], f"it found the insert in {min(fc)} to {max(fc)} of {T} from {Ls[1] // 1000} kb", "data/hprcv2.detection_power_grid.tsv")
    # ---- alignment-free (mash) call, letter only
    KA = D + "kmer_call.arms.tsv"; ka = A.tsv(KA); kr = rows(A, D + "kmer_regions.tsv.xz"); ks = {r["seq"] for r in kr}; fs = set(phr)
    fact("mash call: the per-arm table has the flanks and the PHRs of the final call", all((int(r["n_flanks"]), int(r["paper_phr"])) == (sum(arm[s] == r["arm"] for s in seqs), per_arm[r["arm"]]) for r in ka), KA)
    ko = ks - fs; k8 = [r for r in kr if r["seq"] in ko and arm[r["seq"]] == "chr8q"]; kl = [int(r["region_end"]) - int(r["region_start"]) for r in k8]
    fact("mash call: the k-mer-only PHRs lie on the 41 arms plus chr8q and one chr5p flank", {arm[s] for s in ko} - ARMS == {"chr8q", "chr5p"} and sum(arm[s] == "chr5p" for s in ko) == 1 and sum(arm[s] == "chr8q" for s in ko) == len(k8), D + "kmer_regions.tsv.xz")
    kw = A.grab("scripts/phr_flank5mb/kmer_final33/kmerall_chunk_set.sbatch", r"kmer_pick_windows\.py \$F \$W0/wl (\d+)", int)
    need([L], f"We repeated the call with mash distances on {kw // 1000} kb windows, without alignments, and both calls find a PHR in {comma(len(ks & fs))} flanks, the k-mer call alone in {len(ko)} and the alignment call alone in {'none' if not fs - ks else len(fs - ks)}, on the same {len(ARMS)} arms plus {min(kl) // 1000} to {max(kl) // 1000} kb next to the telomere on {len(k8)} chr8q flanks and {next(int(r["region_end"]) - int(r["region_start"]) for r in kr if r["seq"] in ko and arm[r["seq"]] == "chr5p") // 1000} kb on {W[sum(arm[s] == "chr5p" for s in ko)]} chr5p flank", D + "kmer_regions.tsv.xz, " + KA)
    gp = A.tsv(D + "phr_gaps.tsv.xz"); gr_ = [int(v) for r in gp if r["gap_runs_kb"] != "." for v in r["gap_runs_kb"].split(",")]; gs = [int(r["failed_before_first_pass_kb"]) for r in gp if int(r["failed_before_first_pass_kb"]) > 0]
    fact("gap table: one row per PHR of the final call", sorted(r["seq"] for r in gp) == sorted(phr) and all(int(r["phr_bp"]) == flen[r["seq"]] for r in gp), D + "phr_gaps.tsv.xz")
    need([P], f"{comma(sum(r['gap_runs_kb'] != '.' for r in gp))} PHRs bridge internal gaps of {min(gr_)}-{max(gr_)} kb, and {len(gs)} PHRs begin with {min(gs)} or {max(gs)} kb that failed next to the telomere", D + "phr_gaps.tsv.xz")
