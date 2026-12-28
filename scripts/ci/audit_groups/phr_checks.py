"""Group phr_checks: checks of the PHR definition (letter Referee #1 Major point 8, paper Methods "Alignment-free check of PHR calling").

Final set: 18,794 flanks, 15,641 PHRs, call w500final33.f773342 (data/all-vs-all.1Mb.p95.id95.len.final33.tsv, md5 equal to the cluster file).
Compact copies of the cluster tables are in data/audit_sources/phr_checks/ (MANIFEST.tsv, written by make_phr_checks_sources.sh).
No expected value is typed here: every number is computed from a table or grabbed from the script or log that ran the analysis."""
import collections, itertools, math, re, shutil, statistics as st, subprocess, sys, tempfile
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from scipy.stats import spearmanr

G = "phr_checks"; D = "data/audit_sources/phr_checks/"; FINAL = "data/all-vs-all.1Mb.p95.id95.len.final33.tsv"
ACRO = {"chr13", "chr14", "chr15", "chr21", "chr22"}  # acrocentric chromosomes (their p arms carry the rDNA)


def rd(x, nd): return Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-nd), ROUND_HALF_UP)  # round half up
def fx(x, nd): return format(rd(x, nd), "f")  # fixed decimals, zeros kept: 1.00
def sg(x, nd):  # at most nd decimals and at least one: 5.00 -> 5.0, 3.555 -> 3.56
    s = format(rd(x, nd).normalize(), "f"); return s if "." in s else s + ".0"
def pg(x, nd=0): return format(rd(100 * x, nd).normalize(), "f")  # a fraction as percent without trailing zeros: 0.995 -> 99.5, 1.0 -> 100
def kb(x): return f"{x / 1000:g}"
def plen(r): return 0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])  # PHR length of a calls.tsv row
def parm(r): return r["self_chr"] + r["arm"][0]  # chr17 + parm -> chr17p
def lst(a, sep=" and "): a = list(a); return a[0] if len(a) == 1 else ", ".join(a[:-1]) + sep + a[-1]
def endkey(e): m = re.fullmatch(r"(?:chr)?([0-9XY]+)_?([pq])", e); return ({"X": 23, "Y": 24}.get(m[1]) or int(m[1]), m[2])
def ends(a): return lst([re.sub(r"^chr|_", "", e) for e in sorted(a, key=endkey)])  # 2p, 3p and 11q
def ari(a, b):  # adjusted Rand index of two {item: community} on their common items, as scripts/community_rerun/compare_partitions.py
    com = sorted(set(a) & set(b)); n = len(com); c2 = lambda k: k * (k - 1) / 2
    ct = collections.Counter((a[x], b[x]) for x in com); ga = collections.Counter(a[x] for x in com); gb = collections.Counter(b[x] for x in com)
    sij, si, sj = (sum(c2(v) for v in c.values()) for c in (ct, ga, gb)); e = si * sj / c2(n); m = (si + sj) / 2
    return (sij - e) / (m - e), n, len(ga), len(gb)


def run(A):
    P, Lt, W = A.PAPER, A.LETTER, A.WORD
    LIT = lambda t, i: A.lit(t, A.EXEMPT[i])  # 0 figure/table/section, 1 identifier, 2 date, 3 name, 4 definition, 5 cited publication
    td = tempfile.mkdtemp(prefix="phr_checks_")
    def tmp(name, text): p = Path(td) / name; p.write_text(text); return str(p)
    def call(*cmd):
        A.log("run", " ".join(map(str, cmd))); r = subprocess.run(cmd, capture_output=True, text=True, cwd=A.ROOT); A.log("exit", r.returncode, "stderr tail", r.stderr[-200:].strip())
        if r.returncode: raise SystemExit(f"command failed: {cmd}\n{r.stderr}")
        return r.stdout, r.stderr
    def part(p): rows = A.tsv(p); a, c = list(rows[0])[:2]; return {r[a]: r[c] for r in rows}
    def mat(p): rows = [l.split("\t") for l in A.raw(p).splitlines()]; cols = rows[0][1:]; return {(r[0], c): float(x) for r in rows[1:] for c, x in zip(cols, r[1:])}
    fin = A.tsv(FINAL); F = {r["seq"]: r for r in fin}; nfl = len(fin); phr = [r for r in fin if plen(r) > 0]; nphr = len(phr); arms41 = {parm(r) for r in phr}; flanks = set(F)
    A.log(f"phr_checks: final call {nfl} flanks, {nphr} with a PHR, {nfl - nphr} without, {len(arms41)} arms with PHRs")
    A.fact(G, "the final call holds one row per flank", len(F) == nfl, FINAL)
    kc = A.tsv(D + "kmer_call.tsv.xz"); FL = {int(r["flank_len"]) for r in kc}; A.fact(G, "all flanks have the same length", len(FL) == 1, D + "kmer_call.tsv.xz"); FL = FL.pop()
    caller = "scripts/community/flank5mb_phr_call.sbatch"  # parameters of the PHR call, from the sbatch that ran it
    window, minid, minout, mindiff, mincnt, stop = (A.grab(caller, rx, c) for rx, c in ((r"--window (\d+)", int), (r"--min-identity (0\.\d+)", float), (r"--min-output-length (\d+)", int), (r"--min-diff-chrs (\d+)", int), (r"--min-count (\d+)", int), (r"--min-consecutive-stop (\d+)", int)))
    wf_p = A.grab("scripts/community/flank5mb_wfmash_split.sbatch", r"\$WF -p (\d+)", int); F001 = A.grab("scripts/phr_flank5mb/final33/submit_allF001.sh", r'--extra "-F (0\.\d+)"')
    A.fact(G, "the identity of the call is the identity of the alignment (wfmash -p)", round(100 * minid) == wf_p, caller + " + scripts/community/flank5mb_wfmash_split.sbatch")
    xyp = [r for r in fin if r["self_chr"] in ("chrX", "chrY") and r["arm"] == "parm"]; nxy = len(xyp)

    # ================= the 33 excluded ends (letter, first paragraphs)
    gr = {r["flank"]: r["group"] for r in A.tsv("paper_prep/_brainstorming/wrong_ends/groups.tsv")}; we = {r["flank"]: r for r in A.tsv("paper_prep/_brainstorming/wrong_ends/wrong_ends.tsv")}
    ctrl = [k for k, v in gr.items() if v.startswith("Controls")]; excl = [k for k in gr if k not in ctrl]; ne = len(excl); src = "paper_prep/_brainstorming/wrong_ends/{groups,wrong_ends}.tsv"
    A.fact(G, "no excluded end is in the final flank set and the control ends are", not any(k in F for k in excl) and all(k in F for k in ctrl), src)
    ms = A.tsv(D + "mscreen.flanks.tsv.xz"); A.fact(G, "the flanks before the exclusion (mash screen set) minus the excluded ends are the final flanks", {r["flank"] for r in ms} - set(excl) == flanks and len(ms) - ne == nfl, D + "mscreen.flanks.tsv.xz")
    gn = lambda p: sum(gr[k].startswith(p) for k in excl); g1, g2, g3, g4 = gn("Internal"), gn("N run"), gn("Short outer"), gn("Scaffolding"); ngr = len({gr[k] for k in excl}); A.fact(G, "the four groups hold all excluded ends", g1 + g2 + g3 + g4 == ne, src)
    ont0 = [we[k] for k in excl if we[k]["cross_ont"] == "0"]; jk = [float(r["join_kb_after_telomere"]) for r in ont0]; cont = [int(we[k]["cross_ont"]) for k in ctrl]
    lv = {r["flank"]: r["hprc_t2t_level"] for r in A.tsv("scripts/phr-detection/flank_joins_read_check.tsv")}; chim = (lambda keys: [next((r["level"] for f in sorted((A.ROOT / "data/audit_sources/survey/hprc_t2t").glob("*.tsv")) for r in A.tsv("data/audit_sources/survey/hprc_t2t/" + f.name) if r["sequence_id"] == k.split(":")[0]), "not T2T") for k in keys])([k for k in excl if gr[k].startswith("Scaffolding")])  # level of the contig in the HPRC table of its assembly, "not T2T" when the table does not list it
    nscaf = sum(lv[k] == "scaffold" for k in excl if k in lv) + sum(c == "scaffold" for c in chim); ncontig = sum(lv[k] == "contig" for k in excl if k in lv); lsrc = "scripts/phr-detection/flank_joins_read_check.tsv + " + "data/audit_sources/survey/hprc_t2t/"
    A.fact(G, "the release label is known for all excluded ends (read-check table for all but the chimeras, the HPRC tables of their assemblies for the three chimeras)", sum(k in lv for k in excl) + len(chim) == ne and sum(k in lv for k in excl if gr[k].startswith("Scaffolding")) == 0 and len(chim) == g4, lsrc)
    A.fact(G, "no excluded end is a gapless telomere-to-telomere contig", ncontig == 0 and "contig" not in chim, lsrc)
    A.need(G, Lt, f"we found {ne} chromosome ends with an assembly error near the telomere, and we excluded them", src)
    A.need(G, Lt, f"They fall in {W[ngr]} groups, an internal telomere and TAR1 (telomere-associated repeat {LIT('1', 1)}) next to an N run ({g1} ends), an N run that no read crosses ({g2}), a short outer piece ending in telomeric repeat ({g3}), and scaffolding chimeras, including the NA18982 18q flank that the submitted version already excluded ({g4}).", src)
    A.need(G, Lt, f"In {len(ont0)} of them no ONT read crosses the join, {min(jk):g} to {max(jk):g} kb from the terminal telomere, whereas {min(cont)} to {max(cont)} ONT reads cross the N runs of {len(ctrl)} control ends whose joins are correct.", src)
    A.need(G, Lt, f"The release labels {nscaf} of the {ne} as telomere-to-telomere scaffolds and none as gapless telomere-to-telomere contigs.", lsrc)

    # ================= wfmash -F 0.01 on the X and Y p-arm targets (calls.w500all: default filter, calls.w500xpF001: -F on the 419 targets, same 18,827 flanks)
    ca = {r["seq"]: r for r in A.tsv(D + "calls.w500all.tsv.xz")}; A.log(f"phr_checks: -F test calls hold {len(ca)} flanks, {len(set(ca) - flanks)} of them are excluded ends and are not used"); cb = {r["seq"]: r for r in A.tsv(D + "calls.w500xpF001.tsv.xz")}; chg = [k for k in ca if plen(ca[k]) != plen(cb[k])]
    A.fact(G, "the call with -F on the X and Y p targets is the final call on those flanks", all((cb[r["seq"]]["region_start"], cb[r["seq"]]["region_end"]) == (r["region_start"], r["region_end"]) for r in xyp), FINAL + " + " + D + "calls.w500xpF001.tsv.xz")
    TH_XP = 50_000; xp = [k for k in ca if parm(ca[k]) == "chrXp"]; short = lambda c: sum(plen(c[k]) < TH_XP for k in xp); xsrc = D + "calls.w500{all,xpF001}.tsv.xz"
    arr = {l.split("\t")[0]: l.split("\t") for l in A.raw("paper_prep/_brainstorming/kmer_arm/xp_tandem/xyp.array61.tsv").splitlines()}
    A.fact(G, "the -F test alignments are the X and Y p flanks of the final set, and nothing else changed", set(arr) == {r["seq"] for r in xyp} and set(ca) - flanks == set(excl) and all(k in arr for k in chg), "paper_prep/_brainstorming/kmer_arm/xp_tandem/xyp.array61.tsv + " + xsrc)
    A.fact(G, "only Xp and Yp PHRs changed", {parm(ca[k]) for k in chg} <= {"chrXp", "chrYp"}, xsrc)
    up, down = [k for k in chg if plen(cb[k]) > plen(ca[k])], [k for k in chg if plen(cb[k]) < plen(ca[k])]; A.fact(G, "one PHR got shorter", len(down) == 1, xsrc); dn = down[0]
    A.need(G, Lt, f"When we reran wfmash with `-F {F001}` on the {nxy} X and Y p-arm targets, Xp PHRs shorter than {kb(TH_XP)} kb went from {short(ca)} to {short(cb)}, and only Xp and Yp PHRs changed.", xsrc)
    smp = A.grab("scripts/final33_reruns/response_fig1_xp_filter.py", r"\((HG\d+#\d)\)"); ex = next(k for k in arr if k.startswith(smp + "#")); a0, a1 = arr[ex][1:3]; fg = {int(r["window_start_kb"]): r for r in A.tsv("response/figures/Response_Fig1_xp_filter.tsv")}
    W0, W1 = 20, 65  # windows quoted by the letter: from the end of the default PHR of the example to the last window before the default call recovers
    A.fact(G, "the quoted windows start where the default PHR of the example ends", W0 * 1000 == plen(ca[ex]), xsrc)
    sel = [r for s, r in fg.items() if W0 <= s < W1]; d = [int(r["default_xy_p_flanks"]) for r in sel]; f1 = [int(r["F001_xy_p_flanks"]) for r in sel]
    A.need(G, Lt, f"Response Figure {LIT('1', 0)} shows one Xp flank, {smp.split('#')[0]}#{LIT(smp.split('#')[1], 3)}, where the array spans {a0} to {a1} kb from the telomere: with the default filter {min(d)} to {max(d)} X and Y p flanks align in each {kb(window)} kb window from {W0} to {W1} kb and the PHR stops at {kb(plen(ca[ex]))} kb, against {min(f1)} to {max(f1)} flanks and a PHR of {kb(plen(cb[ex]))} kb with `-F {F001}` (response/figures/Response_Fig1_xp_filter.pdf).", "response/figures/Response_Fig1_xp_filter.tsv + paper_prep/_brainstorming/kmer_arm/xp_tandem/xyp.array61.tsv + " + xsrc)
    A.need(G, Lt, f"Across the {nxy} targets {len(chg)} PHRs change, {len(up)} longer and {len(down)} shorter ({kb(plen(ca[dn]))} to {kb(plen(cb[dn]))} kb).", xsrc)
    A.need(G, Lt, f"We excluded the {ne} ends and reran wfmash with `-F {F001}` on all targets, and we redid the PHR call and the analyses downstream of it on this final set of {nfl:,} flanks and {nphr:,} PHRs.", FINAL)

    c0_ = {k: r for k, r in ca.items() if k in flanks}; och = [k for k in c0_ if plen(c0_[k]) != plen(F[k]) and parm(F[k]) not in ("chrXp", "chrYp")]; dl_ = [plen(F[k]) - plen(c0_[k]) for k in och]; top_ = collections.Counter(parm(F[k]) for k in och).most_common(1)[0]; csrc_ = D + "calls.w500all.tsv.xz + " + FINAL
    cnt_ = lambda c: collections.Counter(parm(c[k]) for k in c0_ if plen(c[k]) > 0); A.fact(G, "the number of PHRs on each arm is the same with both aligner settings", cnt_(c0_) == cnt_(F), csrc_)
    A.need(G, Lt, f"With this setting on all targets, {len(och)} PHRs on {len({parm(F[k]) for k in och})} other arms also change length ({sum(x < 0 for x in dl_)} shorter and {sum(x > 0 for x in dl_)} longer, median change {kb(-int(st.median(dl_)))} kb shorter, {top_[1]} of them on {top_[0].removeprefix('chr')}), and the number of PHRs on each arm stays the same.", csrc_)

    # ================= 5 Mb flanks (full5mb.vs_w500final33.tsv: one row per flank, PHR length of the final call, replayed at 500 kb and called at 5 Mb)
    s5 = D + "full5mb.vs_w500final33.tsv.xz"; v5 = A.tsv(s5); lp, l5, lr = (lambda r: int(r["len_paper"])), (lambda r: int(r["len_5mb"])), (lambda r: int(r["len_replay500"])); MB5 = max(int(r["flank_bp"]) for r in v5) // 10 ** 6
    A.fact(G, "the 5 Mb table has the 18,794 flanks of the final set and the PHR length of the final call", {r["seq500"] for r in v5} == flanks and all(lp(r) == plen(F[r["seq500"]]) for r in v5), s5)
    cens = [r for r in v5 if lp(r) >= FL]; ncen = len(cens); isac = lambda r: r["arm"][:-1] in ACRO and r["arm"].endswith("p"); isxy = lambda r: r["arm"] in ("chrXp", "chrYp")
    ac, xy, ot = [r for r in cens if isac(r)], [r for r in cens if isxy(r)], [r for r in cens if not isac(r) and not isxy(r)]; A.fact(G, "the PHRs that reach the end of the 500 kb flank are on acrocentric p arms, Xp, Yp or other ends", len(ac) + len(xy) + len(ot) == ncen, s5)
    amed = {a: st.median(l5(r) for r in ac if r["arm"] == a) / 1e6 for a in {r["arm"] for r in ac}}; ac_lo, ac_hi = min(amed.values()), max(amed.values())
    reach = sum(l5(r) >= min(MB5 * 10 ** 6, int(r["flank_bp"])) - window for r in ac)  # the PHR ends in the last 5 kb window of the flank (or of a contig shorter than 5 Mb)
    US = D + "full5mb.unspanned.tsv"; us = {r["seq5"]: [int(x) for x in r["places_no_ont_read_spans"].split(",")] if r["places_no_ont_read_spans"] not in (".", "NA") else [] for r in A.tsv(US)}; nos = {r["seq5"] for r in A.tsv(US) if r["ont_scan"] == "no"}
    A.fact(G, "the read scan table has every flank with a PHR of 500 kb, and only flanks of HG002 and CHM13 have no scan", set(us) == {r["seq5"] for r in cens} and {k.split("#")[0] for k in nos} <= {"HG002", "CHM13"}, US)
    cr_ = lambda v: [r for r in v if any(FL <= x < l5(r) for x in us[r["seq5"]])]; cl_ = lambda v: [l5(r) for r in v if not any(FL <= x < l5(r) for x in us[r["seq5"]])]; m_ = lambda v: st.median(v) / 1e6; ANC = A.grab("scripts/phr-detection/flank_span_scan.py", r'"--anchor", type=int, default=(\d+)', int) // 1000
    sc_ = lambda v: [r for r in v if r["seq5"] not in nos]; ind_ = {k.split("#")[0] for k in us if k not in nos}; A.fact(G, "every PHR without a scan is on an acrocentric short arm or on Xp or Yp, and the individuals of the scan are all but HG002 and CHM13", len(sc_(ac)) + len(sc_(xy)) + len(nos) == len(ac) + len(xy) and ind_ == {r["seq5"].split("#")[0] for r in v5} - {"HG002", "CHM13"}, US + " + " + s5)
    mm_ = [f"{x:.{k}f}" for x, k in ((m_(cl_(sc_(ac))), 1), (m_([l5(r) for r in sc_(ac)]), 1), (m_(cl_(sc_(xy))), 2), (m_([l5(r) for r in sc_(xy)]), 2))]; A.fact(G, "the Xp and Yp median is the same with and without the unspanned places at the printed precision", mm_[2] == mm_[3], US)
    for d_ in (A.PAPER, Lt): A.need(G, d_, f"In the {len(ind_)} individuals whose ONT reads are aligned to their own assemblies (all but HG002), {len(cr_(ac))} of the {len(sc_(ac))} PHRs that reach {kb(FL)} kb on the acrocentric short arms and {len(cr_(xy))} of the {len(sc_(xy))} on Xp and Yp cross a place beyond {kb(FL)} kb that no ONT read spans with {ANC} kb on each side. Without them the median is {mm_[0]} instead of {mm_[1]} Mb on the acrocentric short arms and stays at {mm_[2]} Mb on Xp and Yp.", US + " + " + s5)
    same = sum(lp(r) == lr(r) for r in v5); olo, ohi = min(l5(r) for r in ot), max(l5(r) for r in ot); xymed = st.median(l5(r) for r in xy) / 1e6
    am = {r["arm"] for r in v5 if l5(r) > 0}; A.fact(G, "the 5 Mb call has PHRs on the same 41 arms as the final call", am == {r["arm"] for r in v5 if lp(r) > 0} == arms41, s5)
    med_out = [st.median(f(r) for r in v5 if f(r) > 0 and not isac(r) and not isxy(r)) for f in (lp, l5)]; A.fact(G, "outside the acrocentric p and X/Y p arms the median PHR length is the same at 500 kb and 5 Mb", med_out[0] == med_out[1], s5)
    annot = [l.split("\t") for l in A.raw("data/chm13-annotations.bed").splitlines()]; par1 = [int(l[2]) for l in annot if l[3] == "PAR1"]
    A.fact(G, "the median of the Xp and Yp PHRs at 5 Mb lies between the end of PAR1 on chrX and on chrY", min(par1) / 1e6 <= xymed <= max(par1) / 1e6, "data/chm13-annotations.bed + " + s5)
    A.need(G, Lt, f"Right-censoring and {MB5} Mb flanks.", s5); A.need(G, A.PAPER, f"A PHR reaches the end of its flank when it covers the whole {kb(FL)} kb flank, or, on the {MB5} Mb flanks, when it ends in the last {window // 1000} kb window of the flank or of a shorter contig", s5)
    A.need(G, Lt, f"We repeated the alignment and the PHR call on {MB5} Mb flanks with the same caller and parameters, on the final set of {nfl:,} flanks.", s5)
    A.need(G, Lt, f"Of the {ncen:,} PHRs that reached {kb(FL)} kb (of {nphr:,}), {len(ac)} are on the acrocentric short arms (median {sg(ac_lo, 2)} to {sg(ac_hi, 2)} Mb per arm, {reach} reach the end of the flank) and {len(xy)} on Xp and Yp (median {sg(xymed, 2)} Mb, the PAR1 boundary).", s5)
    A.need(G, Lt, f"The other {W[len(ot)]} end between {kb(olo)} and {kb(ohi)} kb.", s5)
    A.need(G, Lt, f"Within {kb(FL)} kb the PHR length is identical in {fx(100 * same / nfl, 1)}% of flanks ({same:,} of {nfl:,}), the {len(am)} arms with PHRs do not change, and outside the acrocentric short arms and Xp/Yp the median stays at {kb(med_out[0])} kb.", s5)
    dl5 = collections.defaultdict(list); n5 = collections.Counter(r["arm"] for r in v5)
    for r in v5:
        if lp(r) != lr(r): dl5[r["arm"]].append((lr(r) - lp(r)) // 1000)
    q5, q4 = dl5["chr5q"], dl5["chr4q"]; d4 = collections.Counter(q4).most_common(1)[0]
    A.fact(G, "the arms with the most changed lengths are 5q, Yq and 4q, all Yq PHRs change, and 5q PHRs only grow, by two values", sorted(dl5, key=lambda a: -len(dl5[a]))[:3] == ["chr5q", "chrYq", "chr4q"] and len(dl5["chrYq"]) == n5["chrYq"] and len(set(q5)) == 2 and min(q5) > 0, s5)
    A.need(G, Lt, f"The other {nfl - same} change length, {len(q5)} of the {n5['chr5q']} on 5q ({min(q5)} or {max(q5)} kb longer), all {n5['chrYq']} on Yq and {len(q4)} of the {n5['chr4q']} on 4q ({d4[1]} of them {d4[0]} kb longer) among them.", s5)
    A.need(G, Lt, f"The censoring is therefore confined to the two compartments that we already treat separately and to those {W[len(ot)]} PHRs, and elsewhere the {kb(FL)} kb flank moves the inner boundary of some PHRs, most often on 5q, without changing the arms or the median length.", s5)
    bw = A.grab("submission/scripts/figures/make_fig1b_lengths.R", r"binwidth_kbp <- (\d+)", int) * 1000; n490 = sum(plen(r) >= FL - bw for r in fin)  # last length column of Fig. 1b
    A.need(G, Lt, f"We relabelled the last length column of Fig. 1b as {kb(FL)}+, and its legend now states that this column holds the {n490:,} PHRs of {kb(FL - bw)} kb or more, among them the {ncen:,} that reach the edge of the {kb(FL)} kb flank, whose length is a lower bound.", s5 + " + submission/scripts/figures/make_fig1b_lengths.R")
    A.need(G, Lt, f"We added the {MB5} Mb result as a sentence after the PHR length distribution and in Methods.", s5)
    A.need(G, Lt, f"to the {nphr - ncen:,} of {nphr:,} PHRs that end inside the flank, and we give the {ncen:,} that reach its edge, {len(ac)} on the acrocentric short arms, {len(xy)} on Xp and Yp and {len(ot)} on other ends, as lower bounds.", s5)
    A.need(G, Lt, f"At {MB5} Mb the Xp and Yp PHRs end at a median of {sg(xymed, 2)} Mb, the PAR1 boundary, so the call recovers PAR1 once the flank is long enough.", s5)
    # Yq: the PHRs that grow from the PAR2 length to 425-440 kb at 5 Mb
    yq = [r for r in v5 if r["arm"] == "chrYq" and lp(r) > 0]; nyq = len(yq); ypw = collections.defaultdict(list); ysrc = D + "full5mb.yq.per_window.tsv.xz"
    for r in A.tsv(ysrc): ypw[r["seq"]].append(r)
    for v in ypw.values(): v.sort(key=lambda r: int(r["dist_from_telomere"]))
    added = [ypw[r["seq5"]][k] for r in yq for k in range(lp(r) // window, l5(r) // window)]; nadd = len(added)  # window k of the flank, counted from the telomere
    A.fact(G, "every Yq flank has per-window rows beyond the end of its 5 Mb PHR, all added windows pass and the window after the PHR fails", all(len(ypw[r["seq5"]]) > l5(r) // window for r in yq) and all(r["passes_threshold"] == "True" for r in added) and all(ypw[r["seq5"]][l5(r) // window]["passes_threshold"] == "False" for r in yq), ysrc)
    A.fact(G, "every added Yq window is shared with an acrocentric chromosome and none with chrX", all(set(r["chrs_involved"].split(",")) & ACRO for r in added) and not any("chrX" in r["chrs_involved"].split(",") for r in added), ysrc)
    yqf = {r["seq5"]: r for r in yq}; psrc = D + "full5mb.yq_partners.tsv.xz"; pa = [r for r in A.tsv(psrc) if lp(yqf[r["yq_flank"]]) <= int(r["bin_start_bp"]) < l5(yqf[r["yq_flank"]])]
    A.fact(G, "the p-arm partners of the added Yq windows are acrocentric only (none is chrX) and lie outside the 500 kb flanks", {r["partner_chr"] for r in pa} <= ACRO and min(int(r["min_partner_start"]) for r in pa) > FL, psrc)
    pmin, pmax = math.floor(min(int(r["min_partner_start"]) for r in pa) / 1e6), math.ceil(max(int(r["max_partner_end"]) for r in pa) / 1e6)
    A.need(G, Lt, f"The {nyq} Yq PHRs grow from {kb(min(lp(r) for r in yq))}-{kb(max(lp(r) for r in yq))} kb (PAR2) to {kb(min(l5(r) for r in yq))}-{kb(max(l5(r) for r in yq))} kb, because the satellite next to PAR2 (beta satellite, HSat3 and a composite satellite in the CHM13 annotation) matches sequence that the acrocentric short arms carry {pmin}-{pmax} Mb from their telomere, outside their {kb(FL)} kb flanks, so all {nadd:,} added {kb(window)} kb windows are shared with acrocentric short arms and none with chrX.", s5 + " + " + ysrc + " + " + psrc)
    # CHM13 PHRs without the acrocentric short arms and the pseudoautosomal regions
    bed = [l.split("\t") for l in A.raw("data/chm13.phrs.final.bed").splitlines()]; pars = [(l[0], int(l[1]), int(l[2])) for l in annot if l[3].startswith("PAR") and l[0] == "chrX"]; bl = lambda b: int(b[2]) - int(b[1])
    A.fact(G, "the CHM13 PHR bed has the PHR lengths of the final call on the CHM13 flanks", sorted(map(bl, bed)) == sorted(plen(r) for r in fin if r["seq"].startswith("CHM13#") and plen(r) > 0), "data/chm13.phrs.final.bed + " + FINAL)
    keep = [b for b in bed if not (b[3].split("_")[0] in ACRO and b[3].endswith("_p")) and not any(b[0] == c and int(b[1]) < e and int(b[2]) > s for c, s, e in pars)]; A.fact(G, "the longest CHM13 PHR outside the acrocentric and PAR ends is shorter than the flank", max(map(bl, keep)) < FL, "data/chm13.phrs.final.bed")
    A.need(G, Lt, f"The {fx(sum(map(bl, keep)) / 1e6, 2)} Mb total excludes the acrocentric short arms and the pseudoautosomal regions, and the longest of the {len(keep)} CHM13 PHRs that make it up is {kb(max(map(bl, keep)))} kb, so the flank does not censor it.", "data/chm13.phrs.final.bed + data/chm13-annotations.bed")

    # ================= sensitivity of the call to its parameters (final33 table and the calls of the variants)
    ssrc = "scripts/cladistics/phr_call_threshold_sensitivity.final33.tsv"; sens = A.tsv(ssrc); narm = [k for k in sens[0] if k.startswith("n_arms_bearing_phr_of")][0]
    base = [r for r in sens if r["variant"] == "REPLICATION_FROM_PER_WINDOW"][0]; A.fact(G, "the sensitivity table is the final call (flanks, PHRs, arms and the parameters of the caller)", (int(base["n_flanks"]), int(base["n_phrs"]), int(base[narm])) == (nfl, nphr, len(arms41)) and (int(base["min_diff_chrs"]), int(base["min_consecutive_stop"]), int(base["min_count_alignments_per_chr"]), int(base["window_bp"])) == (mindiff, stop, mincnt, window), ssrc)
    sw = lambda v: sorted((r for r in sens if r["variant"] == v), key=lambda r: int(r["value"])); st_, fl_, dc_ = sw("SWEEP_CONSECUTIVE_STOP"), sw("SWEEP_FLANK_LIMIT"), {int(r["value"]): r for r in sw("SWEEP_MIN_DIFF_CHRS")}
    A.fact(G, "the stop sweep covers the values below the caller value and the flank-limit sweep gives the same PHRs on the same arms", all(int(r["value"]) < stop for r in st_) and len(st_) == stop - 1 and {r["n_phrs"] for r in fl_} == {base["n_phrs"]} and {r[narm] for r in fl_} == {base[narm]}, ssrc)
    A.need(G, Lt, f"Stopping after {lst([W[int(r['value'])] for r in st_], ' or ')} failed windows instead of {W[stop]} gives {lst([format(int(r['n_phrs']), ',') for r in st_])} PHRs, all on the same {base[narm]} arms.", ssrc)
    SEL = (3, 6, 15)  # the numbers of chromosomes per window that the letter quotes
    A.need(G, Lt, f"Requiring {lst([str(c) for c in SEL], ' or ')} chromosomes per window instead of {mindiff} leaves {lst([dc_[c][narm] for c in SEL])} arms ({lst([format(int(dc_[c]['n_phrs']), ',') for c in SEL])} PHRs).", ssrc)
    vs = "scripts/phr_flank5mb/final33/submit_variants.sh"; var = {v: A.grab(vs, rx, float if v.startswith("id") else int) for v, rx in (("id097", r'\[id097\]="--min-identity (0\.\d+)"'), ("id099", r'\[id099\]="--min-identity (0\.\d+)"'), ("cnt3", r'\[cnt3\]="--min-count (\d+)"'), ("cnt10", r'\[cnt10\]="--min-count (\d+)"'))}
    vc = {v: A.tsv(D + f"calls.{v}.tsv.xz") for v in ("id097", "id099", "cnt3", "cnt10", "masksattelskip", "masksatelteskip")}; vsrc = D + "calls.{id097,id099,cnt3,cnt10,masksattelskip,masksatelteskip}.tsv.xz"
    A.fact(G, "every variant call has the 18,794 flanks of the final set", all({r["seq"] for r in c} == flanks and len(c) == nfl for c in vc.values()), vsrc)
    nv = {v: sum(plen(r) > 0 for r in c) for v, c in vc.items()}
    A.need(G, Lt, f"Raising the identity from {pg(minid)}% to {pg(var['id097'])}% or {pg(var['id099'])}% gives {nv['id097']:,} and {nv['id099']:,} PHRs, and requiring {var['cnt10']} or {var['cnt3']} alignments per chromosome instead of {mincnt} gives {nv['cnt10']:,} and {nv['cnt3']:,} PHRs (Methods).", vs + " + " + vsrc)
    # identity lowered to 90% in the call on the same alignments, and the call without the kept flanks with a place that no ONT read spans
    ck_ = "scripts/phr_flank5mb/final33/submit_checks.sh"; low_ = A.grab(ck_, r"--min-identity (0\.\d+)", float); c90, c130 = (A.tsv(D + f"calls.{v}.tsv.xz") for v in ("id090", "no130")); s90 = ck_ + " + " + D + "calls.id090.tsv.xz"
    A.fact(G, "the 90% call has the flanks of the final set, loses no PHR and shortens none", len(c90) == nfl and {r["seq"] for r in c90} == flanks and all(plen(r) >= plen(F[r["seq"]]) for r in c90), s90)
    gn_ = [r for r in c90 if plen(r) and not plen(F[r["seq"]])]; lg_ = [plen(r) - plen(F[r["seq"]]) for r in c90 if plen(F[r["seq"]]) and plen(r) != plen(F[r["seq"]])]; ga_ = collections.Counter(map(parm, gn_)); gt_ = [f"{ends([a])} ({k})" for a, k in ga_.most_common() if k > 1] + [ends([a]) for a in sorted((a for a, k in ga_.items() if k == 1), key=endkey)]
    for d_ in (A.PAPER, Lt): A.need(G, d_, f"Lowering the identity to {pg(low_)}% in the call, on the same alignments, which start from mappings of at least {wf_p}% estimated identity, gives {sum(plen(r) > 0 for r in c90):,} PHRs on {len({parm(r) for r in c90 if plen(r)})} arms: no PHR is lost, {len(lg_):,} become longer (by {kb(st.median(lg_))} kb in the median) and the {len(gn_)} gained are {kb(min(map(plen, gn_)))} to {kb(max(map(plen, gn_)))} kb long, on {lst(gt_)}.", s90 + " + scripts/community/flank5mb_wfmash_split.sbatch")
    un_ = A.tsv(D + "kept_unspanned.tsv"); k5_ = lambda f: (f.split(":")[0], f.rsplit("_", 1)[1][0]); dr_ = {k5_(r["flank5mb"]) for r in un_}; nr_ = {k5_(r["flank5mb"]) for r in un_ if r["n_runs"] != "."}; s130 = D + "kept_unspanned.tsv + " + D + "calls.no130.tsv.xz"
    A.fact(G, "the flanks without spanning ONT reads belong to individuals of the scan, and the call without them has all the other flanks of the final set", {k.split("#")[0] for k, _ in dr_} <= ind_ and {r["seq"] for r in c130} == {s for s in flanks if k5_(s) not in dr_} and nfl - len(c130) == len(dr_) and all(int(r["place_start"]) < FL for r in un_), s130)
    cg_ = [r for r in c130 if (r["region_start"], r["region_end"]) != (F[r["seq"]]["region_start"], F[r["seq"]]["region_end"])]; dg_ = {abs(plen(r) - plen(F[r["seq"]])) for r in cg_}; A.fact(G, "without them no other flank gains or loses a PHR, the arms are the same and every change has the same size", all(bool(plen(r)) == bool(plen(F[r["seq"]])) for r in c130) and {parm(r) for r in c130 if plen(r)} == arms41 and len(dg_) == 1, s130)
    for d_ in (A.PAPER, Lt): A.need(G, d_, f"In the {len(ind_)} individuals whose ONT reads are aligned to their own assemblies (all but HG002), {len(dr_)} of the retained flanks hold a place that no ONT read spans with {ANC} kb on each side, {len(nr_)} of them at a run of Ns. Without these {len(dr_)} flanks the call gives {sum(plen(r) > 0 for r in c130):,} PHRs on the same {len(arms41)} arms, and {W[len(cg_)] if len(cg_) in W else len(cg_)} other PHRs change, by {kb(max(dg_))} kb.", s130 + " + " + US)

    # telomeric arrays next to a run of Ns in the whole contigs: the retained flanks outside one, the call and the communities without them
    IT, IR, IC, IS, IU = (D + x for x in ("internal_telomeres.tsv", "internal_telomeres.reads.tsv", "calls.no11.tsv.xz", "pggbcomm.no11.arm-leiden.seeds.tsv.xz", "pggbcomm.no11.arm-upgma.communities.tsv")); pit = "scripts/phr-detection/internal_telomeres.py"
    it_ = [l.split("\t") for l in A.raw(IT).splitlines()]; as_ = {r[1] for r in it_ if r[0] == "TOTAL"}; hp_ = {tuple(s.split("#")[:2]) for s in flanks}; used_ = {k5_(s) for s in flanks}
    A.fact(G, "the search read every assembly of the final set and GRCh38", len(as_) == len(hp_) + 1 and {re.match(r"(?i)chm13|(?:hg|na)\d+", x)[0].upper() for x in as_ if "GRCh38" not in x} == {a.upper() for a, _ in hp_}, IT)
    dn_ = [((c, s), int(a) if s == "p" else int(n) - int(b), s == "p" and rep == "CCCTAA" and before != "." or s == "q" and rep == "TTAGGG" and after != ".") for k, _, c, n, a, b, rep, _, before, _, after in (r for r in it_ if r[0] == "ARRAY") for s in "pq" if (c, s) in used_]
    in_ = {}; [in_.setdefault(k, []).append(d) for k, d, _ in dn_ if d < 2 * 10 ** 7]; mb_ = [d / 1e6 for v in in_.values() for d in v]
    A.fact(G, "every array within 20 Mb of the contig end of a retained flank follows the orientation of a chromosome that begins there, and the next one is more than 30 Mb away", all(o for _, d, o in dn_ if d < 2 * 10 ** 7) and min(d for _, d, _ in dn_ if d >= 2 * 10 ** 7) > 3 * 10 ** 7, IT)
    ir_ = A.tsv(IR); A.fact(G, "both read types were counted at every one of these arrays and no read crosses", {(k5_(r["flank"]), t) for r in ir_ for t in (r["tech"],)} == {(k, t) for k in in_ for t in ("ONT", "HiFi")} and len(ir_) == 2 * len(mb_) and all(r["span"] == r["span_any_mapq"] == "0" for r in ir_), IR)
    c11 = A.tsv(IC); A.fact(G, "the call without these flanks has all the other flanks and the same PHRs", {r["seq"] for r in c11} == {s for s in flanks if k5_(s) not in in_} and nfl - len(c11) == len(in_) and all((r["region_start"], r["region_end"]) == (F[r["seq"]]["region_start"], F[r["seq"]]["region_end"]) for r in c11), IC)
    grp_ = lambda d: frozenset(frozenset(a for a, c in d.items() if c == k) for k in set(d.values())); sd_ = collections.Counter(frozenset(frozenset(x.split("+")) for x in r["partition"].split(" | ")) for r in A.tsv(IS)).most_common(1)[0][0]
    A.fact(G, "the most frequent arm-level Leiden partition and the UPGMA communities without these flanks are those of the paper", sd_ == grp_(part("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")) and grp_(part(IU)) == grp_(part("data/audit_sources/community/arm-upgma.communities.tsv")), IS + " + " + IU)
    ar_ = collections.Counter(re.sub("^chr", "", parm(F[s])) for s in flanks if k5_(s) in in_); ac_ = [a for a in ar_ if "chr" + a[:-1] in ACRO and a.endswith("p")]; ot_ = [a for a in ar_ if a not in ac_]; A.fact(G, "one of these flanks is not on an acrocentric short arm", len(ot_) == 1 and ar_[ot_[0]] == 1, IT)
    for d_ in (A.PAPER, Lt): A.need(G, d_, f"We also searched the whole contigs of the {len(hp_)} assemblies for telomeric arrays of at least {kb(A.grab(pit, r'sum.cov.j:j [+] (\d+).. >= 900', int))} kb next to a run of Ns. In {len(in_)} retained flanks such an array lies {min(mb_):.2f} to {max(mb_):.1f} Mb from the contig end and no read crosses the join, so these flanks can belong to another arm than the one we assign. {W[sum(ar_[a] for a in ac_)].capitalize()} are on acrocentric short arms and one on {ot_[0]}. Without these {len(in_)} flanks the call gives {sum(plen(r) > 0 for r in c11):,} PHRs, no other PHR changes, and the arm-level communities, recomputed from the similarities of the same graph without these flanks, are the same.", IT + " + " + IR + " + " + IC + " + " + IS)

    # ================= alignment-free check (paper Methods, letter k-mer paragraph)
    msA = [r for r in ms if r["in_final"] == "1"]; A.log(f"phr_checks: mash screen rows {len(ms)}, kept {len(msA)} (in_final), dropped {len(ms) - len(msA)} (the excluded ends)"); A.fact(G, "the mash screen rows with in_final are the 18,794 final flanks", {r["flank"] for r in msA} == flanks and len(msA) == nfl, D + "mscreen.flanks.tsv.xz")
    mss = "scripts/final33_reruns/mash_screen_chm13.sbatch"; k_scr, s_scr = (A.grab(mss, rx, int) for rx in (r"mash sketch -i -k (\d+) -s \d+", r"mash sketch -i -k \d+ -s (\d+)"))
    mm = re.search(r"(\d+) screen files, (\d+) chromosomes: (.*)", A.raw(D + "mscreen.log")); nref = len(mm[3].split()); A.fact(G, "the mash screen log lists as many sequences as it counts", nref == int(mm[2]), D + "mscreen.log")
    own = st.median(float(r["own_fraction"]) for r in msA); oth = st.median(float(r["best_other_fraction"]) for r in msA); nbet = sum(float(r["best_other_fraction"]) > float(r["own_fraction"]) for r in msA)
    byarm = collections.defaultdict(list)
    for r in msA: byarm[r["arm"].replace("_", "")].append(float(r["best_other_fraction"]))
    armmed = {a: st.median(v) for a, v in byarm.items()}; rank = {a: i + 1 for i, a in enumerate(sorted(armmed, key=lambda a: -armmed[a]))}; NA = len(rank); top = sorted(rank, key=rank.get)[:8]
    nophr = [a for a in rank if a not in arms41]; npr = sorted(nophr, key=lambda a: -rank[a]); mid = npr[1:-1]; A.fact(G, "the arm that shares least in the mash screen has no PHR", rank[npr[0]] == NA, D + "mscreen.flanks.tsv.xz")
    A.fact(G, "after the first arm the five most shared are the acrocentric p arms", set(top[1:6]) == {a for a in rank if a[:-1] in ACRO and a.endswith("p")}, D + "mscreen.flanks.tsv.xz")
    ssc = mss + " + " + D + "mscreen.flanks.tsv.xz"; pv = lambda a: fx(armmed[a], 3)
    A.need(G, P, f"We sketched the {nfl:,} telomere-anchored {kb(FL)} kb flanks with \\textttmash (k={k_scr}, {s_scr:,} hashes) and screened each flank against each of the {nref} CHM13 v2.0 sequences", ssc)
    A.need(G, P, f"A flank's own chromosome accounts for a median {fx(own, 3)} of its k-mers and its best other chromosome for {fx(oth, 3)}, and only {fx(100 * nbet / nfl, 1)}% of flanks match another chromosome better than their own.", ssc)
    A.need(G, P, f"The most shared ends are {top[0]} ({pv(top[0])}), the acrocentric short arms ({', '.join(a + ' ' + pv(a) for a in top[1:6])}) and {top[6]} ({pv(top[6])}), followed by {top[7]} at {pv(top[7])}, and the {W[len(nophr)]} arms on which the alignment caller found no sharing rank low on the same list: {npr[0]} last of {NA}, then {lst(mid)} at ranks {min(map(rank.get, mid))} to {max(map(rank.get, mid))}, and {npr[-1]} at rank {rank[npr[-1]]}.", ssc)
    A.need(G, Lt, f"In a mash screen of the {nfl:,} flanks against each CHM13 chromosome, {npr[0]} ranks last of {NA} arms in sharing with another chromosome, {lst(mid)} rank {min(map(rank.get, mid))} to {max(map(rank.get, mid))}, and {npr[-1]} ranks {rank[npr[-1]]}.", ssc)
    # mash distance between CHM13 arms (one flank per arm) and the communities of the paper (final 754-seed partition)
    asg = "data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"; Pfin = part(asg); ncom = len(set(Pfin.values())); A.fact(G, "the paper partition covers the 41 arms with PHRs", len(Pfin) == len(arms41), asg)
    out, _ = call(sys.executable, "-I", "scripts/community_rerun/partition_impact.py", "mash", asg, asg, tmp("chm13_arms.dist.tsv", A.raw(D + "chm13_arms.dist.tsv.xz")))
    mt = [m for m in (re.match(r"(\S+)\twithin_pairs (\d+)\twithin_median ([\d.]+)\tbetween_pairs (\d+)\tbetween_median ([\d.]+)\tratio ([\d.]+)\ttop10_within (\d+)", l) for l in out.splitlines()) if m][0]
    ntop = A.grab("scripts/community_rerun/partition_impact.py", r"key=lambda kv: kv\[1\]\)\[:(\d+)\]", int); A.fact(G, "all the closest arm pairs are within-community", int(mt[7]) == ntop, "scripts/community_rerun/partition_impact.py")
    A.need(G, P, f"all {W[ntop]} closest arm pairs are within-community, and within-community distances are {fx(float(mt[6]), 2)} of between-community distances.", "scripts/community_rerun/partition_impact.py mash on " + D + "chm13_arms.dist.tsv.xz + " + asg)
    ML = {v: part(D + f"mashcomm.{v}.arm.arm-leiden.communities.tsv") for v in ("final33", "final33_masksattelskip", "final33_masksatelteskip")}; R = {v: ari(q, Pfin) for v, q in ML.items()}; msrc = D + "mashcomm.*.arm.arm-leiden.communities.tsv + " + asg
    A.need(G, P, f"Leiden clustering of the arms by \\textttmash distance gives {R['final33'][2]} communities against our {ncom} (adjusted Rand index {fx(R['final33'][0], 2)}).", msrc)
    refm = mat("data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"); sp = {}
    for v in ML:
        m = mat(D + f"mashcomm.{v}.arm.dist_matrix.tsv"); arms = sorted({a for a, b in m} & {a for a, b in refm}); prs = list(itertools.combinations(arms, 2)); sp[v] = spearmanr([m[p] for p in prs], [refm[p] for p in prs]).statistic
    A.need(G, Lt, f"the adjusted Rand index is {fx(R['final33'][0], 2)} unmasked, {fx(R['final33_masksattelskip'][0], 2)} with satellites and interstitial telomeric repeats masked and {fx(R['final33_masksatelteskip'][0], 2)} with transposable elements also masked ({R['final33_masksatelteskip'][1]} arms, 12q has no PHR left), and the arm-level distances correlate with those of the paper at Spearman {fx(sp['final33'], 2)}, {fx(sp['final33_masksattelskip'], 2)} and {fx(sp['final33_masksatelteskip'], 2)}.", msrc + " + data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv + " + D + "mashcomm.*.arm.dist_matrix.tsv")
    A.need(G, Lt, f"agree with the {ncom} communities of the paper as well as those of the unmasked PHRs do", msrc)
    # k-mer call of the PHRs (all-vs-all mash of 5 kb windows)
    ks = "scripts/phr_flank5mb/kmer_final33/kmerall_chunk_set.sbatch"; kc_ctl = "scripts/phr_flank5mb/kmer_final33/kmerall_controller_set.sbatch"
    kk, ksz = (A.grab(ks, rx, int) for rx in (r"mash sketch -k (\d+) -s \d+", r"mash sketch -k \d+ -s (\d+)")); kd = A.grab(ks, r"mash dist -p \d+ -d (0\.\d+)", float); kw = A.grab(ks, r"kmer_pick_windows\.py \$F \$W0/wl (\d+)", int)
    A.fact(G, "the k-mer call uses the window, the distance and the stopping rule that the caller uses", kw == window and A.grab(kc_ctl, r"\$RD/call ([\d.]+) \d+ paper5", float) == kd and A.grab(kc_ctl, r"\$RD/call [\d.]+ (\d+) paper5", int) == stop, ks + " + " + kc_ctl)
    A.need(G, P, f"We cut every flank into the same {kb(kw)} kb windows from the telomere, sketched each window with \\textttmash (k={kk}, {ksz:,} hashes) and compared it with every window of all {nfl:,} flanks, counting another flank as sharing the window when one of its windows lay within a \\textttmash distance of {kd} (about {pg(1 - kd)}% identity).", ks)
    KC = "scripts/phr-detection/kmer_arm/kmer_phr_call.py"; kchr = A.grab(KC, r"ok = len\(big\) >= (\d+)", int); kmin = A.grab(kc_ctl, r"\$RD/call [\d.]+ \d+ paper(\d+) ", int)
    A.fact(G, "in the k-mer call the own chromosome counts among the chromosomes that pass a window and is dropped from the partners", "part[fl][i] = big - {ch}" in A.raw(KC), KC)
    A.need(G, P, f"A window passed when at least {W[kchr]} chromosomes, its own counting as one, each had at least {W[kmin]} such flanks, and the scan from the telomere stopped after {W[stop]} consecutive failed windows, as in the alignment call.", KC + " + " + kc_ctl)
    A.need(G, Lt, f"We sketched every {kb(kw)} kb window of every flank with mash and counted another flank as sharing the window when one of its windows lay within a mash distance of {kd}.", ks); A.need(G, Lt, f"This call replaces the aligner with k-mer distances and keeps the window, the numbers of chromosomes and flanks, the identity level (mash distance {kd}) and the stopping rule.", ks)
    kcs = D + "kmer_call.tsv.xz"; A.fact(G, "the k-mer call table has the final flanks and the final PHR lengths", {r["flank"] for r in kc} == flanks and all(int(r["paper_len"]) == plen(F[r["flank"]]) for r in kc), kcs)
    ml, pl = (lambda r: int(r["mash_len"])), (lambda r: int(r["paper_len"])); kboth = [r for r in kc if ml(r) > 0 and pl(r) > 0]; kmo = [r for r in kc if ml(r) > 0 and pl(r) == 0]; kpo = [r for r in kc if ml(r) == 0 and pl(r) > 0]; JAC = 0.8  # Jaccard index of the partner chromosomes that the paper reports
    A.fact(G, "no PHR of the alignment call is missing in the k-mer call and the k-mer PHRs share the telomere end of the PHRs", not kpo and all(int(r["mash_start"]) == 0 for r in kc if ml(r) > 0), kcs)
    A.need(G, P, f"Of the {nfl:,} flanks, both calls found a PHR in {len(kboth):,}, the k-mer call alone in {len(kmo)} and the alignment call alone in none.", kcs)
    A.need(G, Lt, f"Of the {nfl:,} flanks, both calls find a PHR in {len(kboth):,}, the k-mer call alone in {len(kmo)} and the alignment call alone in none.", kcs)
    A.need(G, P, f"The PHR ends agreed exactly in {sum(int(r['diff_bp']) == 0 for r in kboth):,} of the {len(kboth):,} shared PHRs and within {kb(window)} kb in {sum(int(r['diff_bp']) <= window for r in kboth):,}, and the partner chromosomes were identical in {sum(float(r['partner_jaccard']) == 1 for r in kboth):,} and overlapped by at least {pg(JAC)}% (Jaccard index) in {sum(float(r['partner_jaccard']) >= JAC for r in kboth):,}.", kcs)
    k8 = [r for r in kmo if r["arm"] == "chr8q"]; k5 = [r for r in kmo if r["arm"] == "chr5p"]; kot = [r for r in kmo if r["arm"] not in ("chr8q", "chr5p")]; extra = {r["arm"] for r in kmo} - arms41
    pc8 = collections.Counter(c for r in k8 for c in r["mash_partners"].split(",")).most_common(3); A.fact(G, "the k-mer PHRs lie on the arms of the final call plus chr8q and chr5p", {r["arm"] for r in kc if ml(r) > 0} == arms41 | {"chr8q", "chr5p"} and extra == {"chr8q", "chr5p"}, kcs)
    A.need(G, P, f"The k-mer PHRs lay on the same {len(arms41)} arms, plus {kb(min(map(ml, k8)))}-{kb(max(map(ml, k8)))} kb next to the telomere on {len(k8)} chr8q flanks, whose telomeric windows matched flanks of {pc8[0][0]} (all {pc8[0][1]}), {pc8[1][0]} ({pc8[1][1]}) and {pc8[2][0]} ({pc8[2][1]}), and {kb(ml(k5[0]))} kb on one chr5p flank.", kcs)
    A.need(G, Lt, f"The k-mer PHRs lie on the same {len(arms41)} arms, plus {kb(min(map(ml, k8)))} to {kb(max(map(ml, k8)))} kb next to the telomere on {len(k8)} chr8q flanks, whose telomeric windows match flanks of {pc8[0][0]}, {pc8[1][0]} and {pc8[2][0]}, and {kb(ml(k5[0]))} kb on one chr5p flank.", kcs)
    A.fact(G, "one chr5p flank carries a k-mer PHR and all chr8q flanks share it with chr9", len(k5) == 1 and pc8[0][1] == len(k8), kcs)
    A.need(G, P, f"The other k-mer-only PHRs were {kb(min(map(ml, kot)))}-{kb(max(map(ml, kot)))} kb long.", kcs)

    # ================= Ambrosini et al. 2007 duplicons (Additional data file 3, parsed from the PDF) against the PHRs
    asrc = D + "ambrosini_s3.tsv.xz"; at = A.tsv(asrc); nmod, nal = len({r["module"] for r in at}), len(at); th90 = A.grab("scripts/ci/ambrosini_vs_phr.py", r"sh = \{(\d+):", int)
    A.fact(G, "every aligned duplicon of the annotation has at least the identity of its BLAST threshold", min(float(r["id_each"]) for r in at) >= th90, asrc)
    amb_out = str(Path(td) / "amb.tsv"); call(sys.executable, "-I", "scripts/ci/ambrosini_vs_phr.py", tmp("amb_in.tsv", A.raw(asrc)), FINAL, amb_out); atab = Path(amb_out).read_text().splitlines()
    A.fact(G, "the Ambrosini table in data/ is the comparison recomputed on the final calls", sorted(atab) == sorted(A.raw("data/hprcv2.phr_vs_ambrosini2007.tsv").splitlines()), "data/hprcv2.phr_vs_ambrosini2007.tsv")
    A.log(f"phr_checks: Ambrosini annotation {nmod} modules, {nal} aligned rows");
    ar = {r["end"]: r for r in (dict(zip(atab[0].split("\t"), l.split("\t"))) for l in atab[1:])}; e40 = [e for e, r in ar.items() if r["amb_shared_bp_id95"] != "NA" and e not in ("Xp_Yp", "Xp", "Yp")]
    A.log(f"phr_checks: Ambrosini ends kept {len(e40)} of {len(ar)} rows (dropped the ends without annotation and the PAR1 rows)"); sh95 = lambda e: int(ar[e]["amb_shared_bp_id95"]); sh90 = lambda e: int(ar[e]["amb_shared_bp_id90"]); hp = lambda e: int(ar[e]["flanks_with_phr"]) > 0
    both, neither = [e for e in e40 if sh95(e) >= minout and hp(e)], [e for e in e40 if sh95(e) < minout and not hp(e)]; amb_only, phr_only = [e for e in e40 if sh95(e) >= minout and not hp(e)], [e for e in e40 if sh95(e) < minout and hp(e)]
    rho = spearmanr([int(ar[e]["amb_extent_id95"]) for e in e40], [float(ar[e]["phr_median_bp"]) for e in e40]).statistic; AS = "data/hprcv2.phr_vs_ambrosini2007.tsv + scripts/ci/ambrosini_vs_phr.py + " + asrc
    A.need(G, Lt, f"(Additional data file {LIT('3', 0)} of Ambrosini et al. {LIT('2007', 5)}, {nmod:,} modules and {nal:,} aligned duplicons, BLAST at {th90}% identity or more on repeat-masked {LIT('500', 5)} kb subtelomere assemblies)", asrc)
    A.need(G, Lt, f"For each of the {len(e40)} ends that the annotation covers outside PAR1 (including Xq and Yq, which carry PAR2), we measured the sequence that has a duplicon on another subtelomere and the extent of that sequence from the telomere.", AS)
    A.need(G, Lt, f"At {pg(minid)}% identity, the identity of our call, {len(both)} ends carry both shared duplicons ({kb(minout)} kb or more) and PHRs, {len(neither)} carry neither ({ends(neither)}, all PHR-free in our call), no end carries shared duplicons without PHRs, and {len(phr_only)} carry PHRs without shared duplicons ({ends(phr_only)}).", AS)
    A.fact(G, "no end carries shared duplicons without PHRs", not amb_only and len(both) + len(neither) + len(phr_only) == len(e40), AS)
    A.need(G, Lt, f"Across the {len(e40)} ends, the extent of the shared duplicons from the telomere correlates with our median PHR length (Spearman ρ = {fx(rho, 2)}).", AS)
    # transposable-element masking removes the PHRs of 7q, 12q and 13q (letter, same paragraph)
    fm, mm_ = vc["masksatelteskip"], {r["seq"]: r for r in vc["masksatelteskip"]}; lost = [r for r in phr if plen(mm_[r["seq"]]) == 0]; gained = [r for r in fm if plen(r) > 0 and plen(F[r["seq"]]) == 0]; nlost = len(lost)
    lby = collections.Counter(parm(r) for r in lost); tot = collections.Counter(parm(r) for r in phr); tes = "scripts/phr-detection/masked_lost_te_content.final.txt"; ter = lambda a: A.grab(tes, rf"lost {a}\tn \d+\tTE median ([\d.]+)", float)
    A.fact(G, "the lost PHRs per arm in the TE content table are the lost PHRs of the final and masked calls", all(A.grab(tes, rf"lost {a}\tn (\d+)", int) == n for a, n in lby.items() if n >= 10) and A.grab(tes, r"lost, all\tn (\d+)", int) == nlost and A.grab(tes, r"kept\tn (\d+)", int) == nphr - nlost, tes + " + " + vsrc)
    te_ends = [e for e in phr_only if lby["chr" + e] * 2 > tot["chr" + e]]; tev = [ter("chr" + e) for e in te_ends]; A.fact(G, "the PHR-only ends other than the first that the letter names are those that TE masking empties", len(te_ends) == len(phr_only) - 1, tes)
    A.need(G, Lt, f"Of the {W[len(phr_only)]} PHR-only ends, Ambrosini et al. report an unsequenced gap next to the telomere of {ends(set(phr_only) - set(te_ends))}", AS)
    A.need(G, Lt, f"on {ends(te_ends)} the PHRs that transposable-element masking removes ({lst([f'{lby[chr_]} of {tot[chr_]}' for chr_ in ['chr' + e for e in sorted(te_ends, key=endkey)]])}) are {pg(min(tev))} to {pg(max(tev))}% transposable elements (medians), which their repeat-masked search does not align.", tes + " + " + vsrc)
    w90 = [e for e in neither if sh90(e) > 0]; w95 = [e for e in w90 if sh95(e) > 0]
    A.need(G, Lt, f"At their own {th90}% threshold, {ends(w90)} also carry {lst([fx(sh90(e) / 1000, 0) for e in sorted(w90, key=endkey)])} kb of shared duplicons, which fall below {pg(minid)}% identity except for {fx(sh95(w95[0]) / 1000, 1)} kb on {ends(w95)}.", AS)

    # ================= detection power: spiked inserts in the PHR-free arms (grid table) and 17p
    gsrc = "data/hprcv2.detection_power_grid.tsv"; pgd = A.tsv(gsrc); garms = sorted({r["arm"] for r in pgd}); free = [a for a in garms if a.replace("_", "") not in arms41]; ctl = [a for a in garms if a not in free]
    Ls, Ds = sorted({int(r["insert_bp"]) for r in pgd}), sorted({float(r["identity"]) for r in pgd}); T = {int(r["targets"]) for r in pgd}; fnd = {(r["arm"], int(r["insert_bp"]), float(r["identity"])): int(r["found"]) for r in pgd}; A.fact(G, "the grid has 40 targets in every condition and every arm, length and identity", len(T) == 1 and len(pgd) == len(garms) * len(Ls) * len(Ds), gsrc); T = T.pop()
    A.fact(G, "the PHR-free arms of the grid are the PHR-free arms of the final call that the mash screen ranks, and the identity of the lowest condition is the identity of the call", set(a.replace("_", "") for a in free) <= set(nophr) and Ds[0] == minid, gsrc)
    gv = lambda arms, ls, d: [fnd[(a, L, d)] for a in arms for L in ls]; s1, s2 = Ls[:1], Ls[1:]; DL, DM, DH = Ds
    A.need(G, Lt, f"In every haplotype of each of the {W[len(free)]} PHR-free arms", gsrc)
    A.need(G, Lt, f"for L = {lst([kb(x) for x in Ls])} kb and D = {lst([pg(x) for x in Ds])}%, and called {T} haplotypes per arm and condition.", gsrc)
    A.fact(G, "at 99% identity every PHR-free arm is detected in all haplotypes at 20 and 50 kb, at 97% too", set(gv(free, s2, DH)) == {T} and set(gv(free, s2, DM)) == {T}, gsrc)
    A.need(G, Lt, f"At {pg(DH)}% identity the call finds the insert in {min(gv(free, s1, DH))} or {max(gv(free, s1, DH))} of {T} haplotypes on every PHR-free arm already at {kb(Ls[0])} kb, and in {min(gv(free, s2, DH))} of {T} at {kb(Ls[1])} and {kb(Ls[2])} kb.", gsrc)
    A.need(G, Lt, f"At {pg(DM)}% it finds it in {min(gv(free, s1, DM))} to {max(gv(free, s1, DM))} of {T} at {kb(Ls[0])} kb and {min(gv(free, s2, DM))} of {T} at {kb(Ls[1])} and {kb(Ls[2])} kb.", gsrc)
    A.need(G, Lt, f"At {pg(DL)}%, the call's identity threshold, it finds it in {min(gv(free, s1, DL))} to {max(gv(free, s1, DL))} of {T} at {kb(Ls[0])} kb and {min(gv(free, s2, DL))} to {max(gv(free, s2, DL))} of {T} at {kb(Ls[1])} and {kb(Ls[2])} kb.", gsrc)
    okc = [a for a in ctl if set(gv([a], s2, DM) + gv([a], s2, DH)) == {T}]; c17 = [a for a in ctl if a not in okc]; A.fact(G, "one control arm is not fully detected", len(c17) == 1, gsrc)
    A.need(G, Lt, f"The controls behave the same way: at {pg(DM)} and {pg(DH)}% the {ends(okc)} PHRs extend over {kb(Ls[1])} and {kb(Ls[2])} kb inserts in {T} of {T} haplotypes.", gsrc)
    best = max(r for a in c17 for r in gv([a], Ls, DL) + gv([a], Ls, DM) + gv([a], Ls, DH)); P17 = "chr17_p_after_phr_"; tg = [l.strip() for l in A.raw(D + "power17p.targets.txt").splitlines()]; ins = {r["flank"]: r for r in A.tsv(D + "power17p.spike.insert.tsv")}; b17 = {r["seq"]: plen(r) for r in A.tsv(D + "power17p.base_call.tsv")}
    A.fact(G, "the 17p targets are final-call flanks, the insert follows the natural PHR of the final call and the base call has the 40 targets", all(int(ins[t]["phr_length_final"]) == plen(F[t]) and t in b17 for t in tg) and len(tg) == T and all(parm(F[t]) == "chr17p" for t in tg), D + "power17p.{targets.txt,spike.insert.tsv,base_call.tsv}")
    miss = []
    for c in (f"{Ls[0]}_{DH}", f"{Ls[2]}_{DM}", f"{Ls[2]}_{DH}"):
        cl = {r["seq"]: plen(r) for r in A.tsv(D + f"power17p.call.{c}.tsv")}; mset = {t for t in tg if not cl[t] > plen(F[t])}; miss.append(mset)  # a target is found when its spiked PHR is longer than the natural one (scripts/phr_flank5mb/power/spike_summary.py)
        A.fact(G, f"in the 17p condition {c} the grid counts the targets that the spiked call extends", T - len(mset) == fnd[("chr17_p", int(c.split("_")[0]), float(c.split("_")[1]))], gsrc + " + " + D + f"power17p.call.{c}.tsv")
    A.fact(G, "the best 17p conditions miss the same haplotypes", len(miss) == 3 and miss[0] == miss[1] == miss[2] and len(miss[0]) == T - best, D + "power17p.call.*.tsv")
    mh = sorted(miss[0]); nat = [plen(F[t]) for t in mh]; bs = [b17[t] for t in mh]
    A.need(G, Lt, f"On {ends(c17)} the PHR extends in at most {best} of {T}, because in the other {T - best} haplotypes the call from the {T} spiked flanks alone truncates the natural PHR (from {kb(min(nat))} to {kb(max(nat))} kb to {kb(min(bs))} to {kb(max(bs))} kb in the same call on the unmodified flanks), so the insert lies out of reach.", D + "power17p.*")
    A.need(G, Lt, f"The spiked calls use the alignments of the {T} spiked flanks only, without the records in which these flanks are queries of other ends, so they are a lower bound of the full call.", "scripts/phr_flank5mb/power/submit_power.sh")
    MAXMISS = 1  # a length is detected on every PHR-free arm when at most one of the haplotypes is missed
    Lmin = lambda d: min(L for L in Ls if all(T - x <= MAXMISS for x in gv(free, [L], d)))
    A.need(G, Lt, f"On each of the {W[len(free)]} arms without PHRs the call therefore detects inserts of 16q sequence of {kb(Lmin(DM))} kb or more at {pg(DM)}% identity, and of {kb(Lmin(DH))} kb or more at {pg(DH)}% (Supplementary Table {A.lit(3, 'reference to a figure, table, section or equation')}).", gsrc)
    calls_ = {f: A.tsv(D + f"calls.{f}.tsv.xz") for f in ("win2500", "win10000", "win20000", "win50000", "cnt3", "cnt10")}; more_ = {parm(r) for c in calls_.values() for r in c if plen(r) > 0} - arms41
    A.fact(G, "5p is the only arm without PHRs that gains PHRs with another window size or another number of alignments per chromosome", more_ == {"chr5p"} and "chr5p" in {a.replace("_", "") for a in free}, D + "calls.{win*,cnt*}.tsv.xz"); A.need(G, Lt, "Of the seven, only 5p gains PHRs when we change the window size or the number of alignments per chromosome (Methods).", D + "calls.{win*,cnt*}.tsv.xz")

    # ================= recovered fractions of known systems in CHM13 (scripts/ci/known_system_recovery.py on the final calls)
    sd = tmp("sd.bed", A.raw(D + "chm13v2.0_SD.full.4_10_18.bed.xz")); parf = tmp("par.bed", "".join("\t".join(l[:4]) + "\n" for l in annot if l[3].startswith("PAR")))
    rec, _ = call(sys.executable, "-I", "scripts/ci/known_system_recovery.py", FINAL, sd, parf); KR = {}
    for l in rec.splitlines():
        m = re.match(r"(.*?)\tflank [^\t]*\tPHR [^\t]*\ttruth in flank (\d+) bp in \d+ intervals[^\t]*\trecovered (\d+) bp = ([\d.]+)%", l)
        if m: KR[m[1]] = (int(m[2]), int(m[3]), float(m[4]))
    kr = lambda pre, key: KR[next(k for k in KR if k.startswith(pre + " ") and key in k)]; k_par2, k_4q, k_10q, k_18p, k_10p = kr("PAR2", "PAR2"), kr("chr4q", "any"), kr("chr10q", "any"), kr("chr18p", "any"), kr("chr10p", "any"); k_4q95 = kr("chr4q", "0.95")
    A.fact(G, "the recovered fraction printed by the script is the recovered bases over the truth in the flank", all(abs(100 * r / t - p) < 0.05 for t, r, p in KR.values()), "scripts/ci/known_system_recovery.py")
    A.fact(G, "restricting the duplications to 95% identity changes 4q only", all(kr(n, "any") == kr(n, "0.95") for n in ("chr10q", "chr10p", "chr18p")) and k_4q != k_4q95, "scripts/ci/known_system_recovery.py")
    idr = float(re.search(r"identity >= ([\d.]+)", next(k for k in KR if "0.95" in k))[1]); A.fact(G, "the restricted identity is the identity of the call", idr == minid, "scripts/ci/known_system_recovery.py")
    f1k = lambda x: fx(x / 1000, 0); f1d = lambda x: fx(x / 1000, 1); rc = lambda k: pg(k[1] / k[0], 1)
    A.need(G, Lt, f"as the share of the truth inside the {kb(FL)} kb flank that the CHM13 PHR covers on the final set.", "scripts/ci/known_system_recovery.py")
    A.need(G, Lt, f"The CHM13 PHR recovers {rc(k_par2)}% of PAR2 ({f1k(k_par2[1])} of {f1k(k_par2[0])} kb inside the flank), {rc(k_4q)}% of the 4q segmental duplications shared with 10q ({f1d(k_4q[1])} of {f1d(k_4q[0])} kb), {rc(k_10q)}% of the 10q duplications shared with 4q ({f1k(k_10q[1])} of {f1k(k_10q[0])} kb), {rc(k_18p)}% of the 18p duplications shared with 10p ({f1k(k_18p[1])} of {f1k(k_18p[0])} kb) and {rc(k_10p)}% of the 10p duplications shared with 18p ({f1k(k_10p[1])} of {f1k(k_10p[0])} kb).", "scripts/ci/known_system_recovery.py on " + FINAL)
    s5 = "data/audit_sources/survey/sat1110.calls.tsv.xz"; xp = [r for r in A.tsv(s5) if r["seq"].startswith("CHM13#0#chrX:") and r["arm"] == "parm"]
    fs = int(re.search(r":(\d+)-", xp[0]["seq"])[1]) - 1; ps, pe = fs + int(xp[0]["region_start"]), fs + int(xp[0]["region_end"]); par1 = [(int(l[1]), int(l[2])) for l in annot if l[0] == "chrX" and l[3] == "PAR1"][0]
    pin = min(pe, par1[1]) - max(ps, par1[0]); ptot = par1[1] - max(fs, par1[0]); over = pe - par1[1]
    A.fact(G, "the CHM13 Xp PHR of the 5 Mb call starts at the flank start and the 500 kb flank lies inside PAR1", len(xp) == 1 and ps == fs and fs + FL <= par1[1], s5 + " + data/chm13-annotations.bed")
    f5 = int(re.search(r":\d+-(\d+)", xp[0]["seq"])[1]) - fs
    A.need(G, Lt, f"In CHM13 the {f5 // 10 ** 6} Mb Xp PHR covers all of PAR1 inside the flank ({pin / 1000:,.0f} of {ptot / 1000:,.0f} kb) and ends {over / 1000:.0f} kb past its boundary, within one {kb(window)} kb window, whereas the {kb(FL)} kb flank lies entirely inside PAR1", s5 + " + data/chm13-annotations.bed")
    A.need(G, Lt, f"Restricting the duplications to {pg(idr)}% identity or more changes only 4q, to {rc(k_4q95)}%.", "scripts/ci/known_system_recovery.py")
    xq = [r for r in fin if parm(r) == "chrXq"]; yqa = [r for r in fin if parm(r) == "chrYq"]; med_xy = st.median(plen(r) for r in xq + yqa if plen(r) > 0); par2 = [int(l[2]) - int(l[1]) for l in annot if l[0] == "chrX" and l[3] == "PAR2"]
    A.need(G, Lt, f"Across all haplotypes the Xq and Yq PHRs have a median length of {kb(med_xy)} kb ({sum(plen(r) > 0 for r in xq)} of {len(xq)} Xq flanks and {sum(plen(r) > 0 for r in yqa)} of {len(yqa)} Yq flanks carry a PHR), against {sg(par2[0] / 1000, 1)} kb for PAR2 on CHM13 chrX.", FINAL + " + data/chm13-annotations.bed")
    pr = "submission/supporting_material/Fig5_pedigree_runs.tsv"; par1_bp = sum(int(r["bp"]) for r in {r["run_id"]: r for r in A.tsv(pr) if r["category"] == "PAR_XY"}.values())
    A.need(G, Lt, f"The {par1_bp // 1000} kb PAR1 tract of the pedigree scan measures something else.", pr)
    A.need(G, Lt, f"first {A.grab('scripts/ci/terra_tip_summary.tsv', r'^composition\tfinal\tall\t[0-9]+\t0-([0-9]+)\tgc\t', int)} kb inside the telomere is the CpG-island TERRA promoter", "scripts/ci/terra_tip_summary.tsv")

    # ================= repeat-masked calls (masked windows skipped)
    med = lambda c: st.median(plen(r) for r in c if plen(r) > 0); ms_, mt_ = vc["masksattelskip"], vc["masksatelteskip"]; am_s, am_t = {parm(r) for r in ms_ if plen(r) > 0}, {parm(r) for r in mt_ if plen(r) > 0}
    A.fact(G, "satellite and telomere masking keeps the 41 arms with PHRs", am_s == arms41, vsrc)
    A.need(G, Lt, f"only alignments that keep {kb(minout)} kb of unmasked sequence count, and windows with less than {kb(minout)} kb of unmasked sequence are skipped, so the scan walks through repeat-dense stretches.", "scripts/phr-detection/find-multichr-regions-incremental.py + " + caller)
    A.need(G, Lt, f"gives {nv['masksattelskip']:,} PHRs ({nphr:,} unmasked) on the same {len(am_s)} arms, with a median length of {kb(med(ms_))} kb ({kb(med(fin))} kb unmasked).", vsrc)
    ovl = []
    for r in phr:
        q = mm_[r["seq"]]; s0, e0 = int(r["region_start"]), int(r["region_end"]); ovl.append(0 if plen(q) == 0 else max(0, min(e0, int(q["region_end"])) - max(s0, int(q["region_start"]))) / (e0 - s0))
    A.need(G, Lt, f"gives {nv['masksatelteskip']:,} PHRs on {len(am_t)} arms, with a median length of {kb(med(mt_))} kb, and the median PHR keeps {pg(st.median(ovl), 1)}% of its unmasked length.", vsrc)
    mf_ = {v: A.tsv(D + f"calls.{v}fail.tsv.xz") for v in ("masksattel", "masksatelte")}; fs_ = D + "calls.{masksattelfail,masksateltefail}.tsv.xz"; ma_ = {v: {parm(r) for r in c if plen(r) > 0} for v, c in mf_.items()}; nf_ = {v: sum(plen(r) > 0 for r in c) for v, c in mf_.items()}
    gone_ = [a[3:] for a in sorted(arms41 - ma_["masksatelte"], key=lambda a: (int(a[3:-1]), a[-1]))]; A.fact(G, "the calls that count masked windows as failed have the flanks of the final set, the first keeps the 41 arms and the second loses two and gains none", all({r["seq"] for r in c} == flanks and len(c) == nfl for c in mf_.values()) and ma_["masksattel"] == arms41 and ma_["masksatelte"] < arms41 and len(gone_) == 2, fs_)
    for d_ in (A.PAPER, Lt): A.need(G, d_, f"When windows with less than {kb(minout)} kb of unmasked sequence count as failed instead of being skipped, the two masks give {nf_['masksattel']:,} PHRs on {len(ma_['masksattel'])} arms and {nf_['masksatelte']:,} on {len(ma_['masksatelte'])} (none on {gone_[0]} and {gone_[1]}), with median lengths of {kb(med(mf_['masksattel']))} and {kb(med(mf_['masksatelte']))} kb.", fs_)
    big = re.findall(r"'(chr\w+)'", A.grab(tes, r"lost on (\[.*?\])", str)); big = sorted(big, key=lambda a: -lby[a]); n4 = sum(lby[a] for a in big); gl = parm(gained[0]); A.fact(G, "one flank gains a PHR and the PHRs lost on the four ends are the number in the TE content table", len(gained) == 1 and A.grab(tes, r"lost on \[.*?\]\tn (\d+)", int) == n4, tes)
    A.fact(G, "all PHRs of the first end are lost", lby[big[0]] == tot[big[0]], tes); nm_ = lambda a: a[3:]
    A.need(G, Lt, f"Of the {nlost:,} PHRs lost (one {gl} flank also gains a PHR, so {nphr:,} - {nlost:,} + {len(gained)} = {nv['masksatelteskip']:,}), {n4:,} lie on {W[len(big)]} ends, {nm_(big[0])} ({lby[big[0]]}, all of its PHRs), {nm_(big[1])} ({lby[big[1]]}), {nm_(big[2])} ({lby[big[2]]}) and {nm_(big[3])} ({lby[big[3]]}).", tes + " + " + vsrc)
    pwt = collections.defaultdict(list)
    for r in A.tsv(D + "masksatelteskip.per_window.tsv.xz"): pwt[r["seq"]].append((int(r["dist_from_telomere"]), r["passes_threshold"] == "True"))
    A.log(f"phr_checks: masked call per-window rows for {len(pwt)} flanks, lost PHRs {nlost}, gained {len(gained)}")
    inwin = {r["seq"]: [p for d_, p in pwt.get(r["seq"], []) if d_ < plen(r)] for r in lost}; zero = sum(not v for v in inwin.values()); some = [len(v) for v in inwin.values() if v]
    A.fact(G, "none of the tested windows inside the lost PHRs passes", not any(any(v) for v in inwin.values()), D + "masksatelteskip.per_window.tsv.xz")
    kept_te = A.grab(tes, r"kept\tn \d+\tTE median ([\d.]+)", float); te4 = [ter(a) for a in big]
    A.need(G, Lt, f"Transposable elements cover a median of {pg(min(te4))} to {pg(max(te4))}% of these PHRs ({pg(kept_te)}% of the PHRs that remain), {zero:,} of the {nlost:,} lost PHRs keep no {kb(window)} kb window with {kb(minout)} kb of unmasked sequence, and the other {len(some)} keep a median of {W[int(st.median(some))]} such window, which does not pass.", tes + " + " + D + "masksatelteskip.per_window.tsv.xz")
    # communities of the repeat-masked PHRs on the pggb graph
    PG = {v: part(D + f"pggbcomm.mask{v}.arm.arm-leiden.communities.tsv") for v in ("sattelskip", "satelteskip")}; PA = {v: ari(q, Pfin) for v, q in PG.items()}
    ups = tmp("upgma_ref.tsv", ""); _, uerr = call("Rscript", "scripts/community_rerun/upgma_arms.R", "data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv", ups); ku = int(re.search(r"UPGMA optimal k (\d+)", uerr)[1]); Uref = part(ups); U = part(D + "pggbcomm.masksattelskip.arm-upgma.communities.tsv"); ua = ari(U, Uref)
    A.fact(G, "the UPGMA of the satellite-masked graph has the clusters of the UPGMA of the paper matrix", ua[0] == 1.0 and ua[2] == ua[3] == ku, "scripts/community_rerun/upgma_arms.R + " + D + "pggbcomm.masksattelskip.arm-upgma.communities.tsv")
    psrc = D + "pggbcomm.mask*.arm.arm-leiden.communities.tsv + " + asg
    A.need(G, Lt, f"With satellites and interstitial telomeric repeats masked, UPGMA gives the same {ku} clusters, and arm-level Leiden gives our {PA['sattelskip'][2]} communities exactly (adjusted Rand index {fx(PA['sattelskip'][0], 2)}).", psrc + " + " + D + "pggbcomm.masksattelskip.arm-upgma.communities.tsv")
    A.need(G, Lt, f"With transposable elements also masked, Leiden gives {PA['satelteskip'][2]} communities on {PA['satelteskip'][1]} arms (adjusted Rand index {fx(PA['satelteskip'][0], 2)})", psrc)

    # ================= pointers to the sections that carry the numbers (end of the letter section)
    A.need(G, Lt, f"(PHR rule as coded, {MB5} Mb sentence)", s5)
    A.need(G, Lt, f"Methods \"Alignment, implicit pangenome graph and PHR detection\" (identity {pg(var['id097'])}% and {pg(var['id099'])}%, {var['cnt3']} and {var['cnt10']} alignments,", vs)
    A.need(G, Lt, f"Fig. 1b legend (saturation at {kb(FL)} kb).", s5)
    A.need(G, Lt, f"Methods \"Exclusions and flank extraction\" (final flank set, {nfl:,} flanks).", FINAL)
    shutil.rmtree(td)
