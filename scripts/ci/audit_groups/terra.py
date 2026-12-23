"""Group terra: the sequence at the tip of the chromosome ends (terminal CpG island, promoter of the telomeric repeat-containing RNA TERRA),
the annotated genes there, the excluded terminal zone, and the exchange-depth ratio R of the letter (Referee #1 Major point 3).
Sources (final set, 18,794 windows, 754-seed partition):
  scripts/ci/terra_tip_summary.tsv, terra_tip_tss.tsv, terra_alignability.tsv   outputs of scripts/ci/terra_tip.sbatch and terra_tip_summary.py
      (commit c94014d, 'recomputed on the final set': tag 'final' = the 18,794 windows of pggb_final33/keep18794.txt, the PAFs of flank5mb/xpF/pafset_allF001)
  data/audit_sources/terra/  keep18794.txt.xz, ed5_arm_curves.tsv.xz (final33_reruns/final/divergence/telomere_end_curves.json, n_files 18794),
      tiers.final.tsv and numbers.final.tsv (final33_reruns/report/), made by scripts/ci/audit_groups/make_terra_sources.sh"""
import re, math, statistics as st
from decimal import Decimal, ROUND_HALF_UP
from scipy.stats import mannwhitneyu


def run(A):
    G, P, L, EX, WORD = "terra", A.PAPER, A.LETTER, A.EXEMPT, A.WORD
    q = lambda x, d: str(Decimal(str(x)).quantize(Decimal(1).scaleb(-d), ROUND_HALF_UP))  # a tie rounds up, as the paper writes 5.25 as 5.3
    pct = lambda s, d: q(Decimal(s) * 100, d)  # the 4-digit decimal of the summary table as a percentage, without float noise
    C, D = "scripts/ci/", "data/audit_sources/terra/"
    SUM, TSS, ALN, SBATCH, COMPY, SUMPY, ALNPY = (C + x for x in ("terra_tip_summary.tsv", "terra_tip_tss.tsv", "terra_alignability.tsv", "terra_tip.sbatch", "terra_tip_composition.py", "terra_tip_summary.py", "terra_alignability.py"))
    FIG = "paper_prep/figures/ed6_telomere_profile/figure_ed6_telomere_profile.py"; K15 = "data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"
    short = lambda arm: re.sub(r"chr(\w+)_([pq])$", r"\1\2", arm)  # chr3_p -> 3p

    # ---- parameters of the final run, read from the scripts that ran it
    TAG = "final"  # the rows of the summary table that belong to the final set (the other tag is the submitted set, 18,827 windows)
    FLANK = A.grab(SBATCH, r"\$2 != (\d+)", int) // 1000                                  # flank length (kb) checked by the sbatch
    OE, GC = A.grab(COMPY, r"int\(oe > ([\d.]+) and gc > [\d.]+\)", float), A.grab(COMPY, r"int\(oe > [\d.]+ and gc > ([\d.]+)\)", float)  # island thresholds
    T2, T5, T1 = (A.grab(SUMPY, rx, int) // 1000 for rx in (r"if r\[3\] <= (\d+)\}", r"if 0 <= d <= (\d+):", r"if r\[3\] <= (\d+)\]"))  # TSS distance cut-offs (kb)
    BEYOND = A.grab(SUMPY, r'b\["from_kb"\] >= (\d+)', int)                              # the tip-gene test uses the bins from this distance (kb)
    ABIN = A.grab(ALNPY, r"dt // (\d+) \* \d+", int) // 1000                              # width (kb) of the alignability bins
    FAR = A.grab(SBATCH, r"terra_alignability\.py \$f \$k \d+ \d+ \d+ (\d+)", int)         # last bin argument: records beyond this distance (kb)
    NEAR = A.grab(SBATCH, r"terra_alignability\.py \$f \$k (\d+) \d+ \d+ \d+", int)        # first bin: its records lie NEAR to NEAR + ABIN kb
    TIP_LO, TIP_HI = (A.grab("scripts/final33_reruns/final33_numbers.py", rx, int) for rx in (r"for lo, hi in \(\((\d+), \d+\)", r"for lo, hi in \(\(\d+, (\d+)\)"))  # telomeric-end bins of R (kb)
    MID = (20, 50)  # distance range (kb) the Results sentence summarizes: selects the bins below
    MU = A.grab("scripts/ci/hprc_heterolog_divergence.py", r"MU = ([\d.e-]+)", float)      # substitutions per base per generation
    CONF = 0.95  # confidence level of the Poisson bound (convention)

    one = A.lit("1", EX[4])  # the value 1 of a ratio (no difference) and of the formula 1/(R-1)
    # ---- tables of the final run
    comp, isl, tipline, mwu = {}, {}, None, None
    for l in A.raw(SUM).splitlines():
        f = l.split("\t")
        if f[0] == "composition" and f[1] == TAG: comp[(f[2], f[4], f[5])] = (int(f[3]), f[9], int(f[7]))  # (sample, interval, measure) -> (windows in the sample, median, windows with a value)
        elif f[0] == "island_0-2kb" and f[1] == TAG and f[2] == "all": isl[f[3]] = (int(f[5]), int(f[7]))  # status -> (windows, windows with an island)
        elif f[0] == "tss_within_2kb_ends": tipline = dict(zip(f[0::2], f[1::2]))
        elif f[0] == "tipgene_mwu" and f[1] == TAG: mwu = dict(zip(f[2::2], f[3::2]))
    med = lambda sample, iv, m: comp[(sample, iv, m)][1]
    keep = A.raw(D + "keep18794.txt.xz").split("\n")[:-1]; nwin = len(keep); nchm = sum(x.startswith("CHM13#0#") for x in keep)
    ivs = sorted({k[1] for k in comp}, key=lambda s: tuple(map(int, s.split("-")))); span = lambda iv: tuple(map(int, iv.split("-")))
    cur = A.tsv(D + "ed5_arm_curves.tsv.xz"); byarm = {}
    for r in cur: byarm.setdefault(r["arm"], []).append((float(r["from_kb"]), float(r["to_kb"]), float(r["ratio"])))
    fact = lambda what, ok, src=SUM: A.fact(G, what, ok, src)
    fact("the composition table of the final set has one row set per window of the final list (18,794 windows)", comp[("all", ivs[0], "gc")][0] == nwin)

    # ---- Results: the island at 0-2 kb
    first = ivs[0]; w = span(first)[1] - span(first)[0]; a, b = (2, 5), (5, 10)  # the two comparison bins of the sentence
    iv = lambda t: f"{t[0]}-{t[1]}"
    oe0, gc0 = q(med("all", first, "cpg_oe"), 2), pct(med("all", first, "gc"), 1)
    fact("the 0-2 kb bin passes both island thresholds and the 2-5 and 5-10 kb bins pass neither", float(med("all", first, "cpg_oe")) > OE and float(med("all", first, "gc")) > GC and all(float(med("all", iv(t), "cpg_oe")) < OE and float(med("all", iv(t), "gc")) < GC for t in (a, b)))
    A.need(G, P, f"We observe a CpG island there (median CpG observed/expected {oe0}, GC {gc0}%), against {q(med("all", iv(a), 'cpg_oe'), 2)} and {pct(med("all", iv(a), 'gc'), 1)}% at {a[0]}-{a[1]} kb and {q(med("all", iv(b), 'cpg_oe'), 2)} and {pct(med("all", iv(b), 'gc'), 1)}% at {b[0]}-{b[1]} kb", SUM)
    unit = A.grab(COMPY, r'TEL = re\.compile\(r"(\w+)\|\w+"\)')
    A.need(G, P, f"it carries a median of {q(med("all", first, 'telo_units_per_kb'), 1)} (TTAGGG)/(CCCTAA) units per kb, where a genuine repeat array runs", SUM)
    fact("a pure (TTAGGG)n array has 1000/6 = 166.7 units per kb, inside the 150-170 of the text", 150 <= 1000 / len(unit) <= 170)
    A.exempt(P, "where a genuine repeat array runs 150-170", EX[4])
    A.need(G, P, f"The island is present at {q(100 * isl['no_tip'][1] / isl['no_tip'][0], 0)}% of windows on arms without an annotated tip gene and {q(100 * isl['tip'][1] / isl['tip'][0], 0)}% of windows on arms with one", SUM)
    fact("the island prevalence rows cover every window of the final list on arms other than chrY", sum(v[0] for v in isl.values()) == sum(not re.search(r"_chrY_[pq]arm$", x) for x in keep), D + "keep18794.txt.xz")

    # ---- Results: what the literature gives (numbers of cited publications)
    cited = EX[5]
    A.exempt(P, "from a 61 bp, a 29 bp and a 37 bp tandem repeat, and the 29 bp and 37 bp elements together form", cited)
    A.exempt(P, "The 29 bp and 37 bp elements alone suffice to drive a reporter, TERRA start sites on XqYq lie 27 nt downstream of the last 37 bp repeat and about 250 bp upstream of the telomeric tract", cited)
    A.exempt(P, "within 1-2 kb of the TTAGGG tract", cited)
    A.exempt(P, "In T2T-CHM13v2.0, 39 of 46 subtelomeres carry a TERRA promoter", cited)
    A.exempt(P, "an older 3.6 kb repeat immediately adjacent to the tract", cited)
    A.exempt(P, "from 62.5% at 1p to 37.5% at 3p against a genome-wide 41.6%", cited)

    # ---- Results and Methods: the 29 bp repeat unit of the TERRA promoter in the first 2 kb
    PU = D + "terra_promoter_unit.tsv.xz"; UPY = C + "terra_promoter/unit29.py"; pu = A.tsv(PU)
    ulen = len(A.grab(UPY, r'^U = "([ACGT]+)"')); mism = A.grab(C + "terra_promoter/make_table.py", r"^D = (\d+)", int)
    fact("the promoter-unit table has one row per window of the final list", sorted(r["window"] for r in pu) == sorted(keep), PU)
    withi = [r for r in pu if r["island_0_2kb"] == "1"]; hit = [r for r in withi if int(r["units_2kb"]) > 0]
    fact("the island calls of the promoter-unit table equal those of the summary on arms other than chrY", sum(not re.search(r"_chrY_[pq]arm$", r["window"]) for r in withi) == sum(v[1] for v in isl.values()), PU + " + " + SUM)
    A.need(G, P, f"{len(hit):,} of the {len(withi):,} flanks with a CpG island ({q(100 * len(hit) / len(withi), 1)}%) carry the {ulen} bp repeat of the TERRA promoter within the same {w} kb", PU)
    NOPROM = {"chr8_q", "chr13_p", "chr14_p", "chr17_p", "chr21_p", "chr22_p", "chrX_p"}  # CHM13 ends without a TERRA promoter in Santagostino et al. 2025 (page 99)
    chm = {re.search(r"_(chr\w+_[pq])arm$", r["window"]).group(1): int(r["units_2kb"]) for r in pu if r["window"].startswith("CHM13#0#")}; prom = [a_ for a_ in chm if a_ not in NOPROM]
    fact("no CHM13 end without a reported promoter has the unit, and the shuffled unit has no match in any flank", NOPROM <= set(chm) and not any(chm[a_] for a_ in NOPROM) and not any(int(r["shuffled_units_2kb"]) for r in pu), PU)
    A.need(G, P, f"non-overlapping matches of the {ulen} bp repeat unit of the Xq TERRA promoter (T2T-CHM13v2.0 chrX:{A.lit('154255311-154256622', cited)}", UPY)
    A.need(G, P, f"with at most {mism} mismatches on either strand. In CHM13 this finds the repeat at {sum(chm[a_] > 0 for a_ in prom)} of the {len(prom)} ends with a reported TERRA promoter and at none of the {WORD[len(NOPROM)]} without", PU)
    A.need(G, P, f"a shuffled unit has no match in the first {w} kb of any flank", PU)
    TPY = C + "terra_promoter/tandem29.py"; gap = A.grab(TPY, r"if h - prev <= K \+ (\d+):", int); MINF = int(A.lit("10", EX[4]))  # arms with fewer flanks are not compared
    run = sorted(int(r["longest_tandem_run"]) for r in hit); at = lambda f_: run[int(f_ * len(run))]; perarm = {}
    for r in hit: perarm.setdefault(re.search(r"_(chr\w+_[pq])arm$", r["window"]).group(1), []).append(r["longest_tandem_run"])
    big = [v for v in perarm.values() if len(v) >= MINF]; fact("the array length varies on every arm with at least 10 flanks that carry the repeat", all(len(set(v)) > 1 for v in big), PU)
    A.need(G, P, f"a tandem array of {q(st.median(run), 0)} units in the median flank (5th to 95th percentile {at(.05)} to {at(.95)}), and the array length varies between flanks of the same arm on all {len(big)} arms with at least {MINF} such flanks", PU)
    A.need(G, P, f"the largest number of consecutive matches that start at most {ulen + gap} bp apart", TPY)

    # ---- Results: genes annotated at the tip
    tss = [(r["arm"], r["gene"], int(r["tss_distance_bp"])) for r in A.tsv(TSS)]
    e2, e5 = {x[0] for x in tss if x[2] <= 1000 * T2}, {x[0] for x in tss if x[2] <= 1000 * T5}; ddx = [x for x in tss if x[1].startswith("DDX11L")]; inside = [x for x in tss if x[2] <= 1000 * T1]
    fact("the TSS table agrees with the summary line (ends within 2 and 5 kb, genes, DDX11L genes)", (len(e2), len(e5), len(tss), len(ddx)) == tuple(int(tipline[k]) for k in ("tss_within_2kb_ends", "tss_within_5kb_ends", "genes_within_5kb", "ddx11l")), TSS + " + " + SUM)
    chm_arms = {re.search(r"_(chr\w+_[pq])arm$", x).group(1) for x in keep if x.startswith("CHM13#0#")}; fact("the CHM13 windows of the final list are one per arm and none is on chrY (CHM13 has no Y)", len(chm_arms) == nchm and not any(a_.startswith("chrY") for a_ in chm_arms) and {a_ for a_ in byarm if not a_.startswith("chrY")} <= chm_arms, D + "keep18794.txt.xz")
    A.need(G, P, f"{WORD[len(e2)].capitalize()} of {nchm} ends have an annotated transcription start site within {T2} kb of the tract and {len(e5)} of {nchm} within {T5} kb", TSS)
    A.need(G, P, f"The DDX11L family supplies {len(ddx)} of the {len(tss)} genes, at {q(min(x[2] for x in ddx) / 1000, 1)}-{q(max(x[2] for x in ddx) / 1000, 1)} kb, and " + " and ".join(f"{x[1]} ({x[2]} bp, {short(x[0])})" for x in sorted(inside, key=lambda x: x[2])) + f" are the only genes inside {T1} kb", TSS)
    # tip-gene arms against the other arms, recomputed from the per-arm curves of the final set
    arm_med = {a_: st.median(v for f_, t_, v in rows if f_ >= BEYOND) for a_, rows in byarm.items() if not a_.startswith("chrY") and any(f_ >= BEYOND for f_, t_, v in rows)}
    x, y = [v for a_, v in arm_med.items() if a_ in e5], [v for a_, v in arm_med.items() if a_ not in e5]; p = mannwhitneyu(x, y, alternative="two-sided").pvalue
    fact("the tip-gene test recomputed from the per-arm curves equals the logged row of the summary (arms, medians, p)", (len(x), len(y), q(st.median(x), 2), q(st.median(y), 2), q(p, 3)) == (int(mwu["n_tip"]), int(mwu["n_other"]), mwu["median_tip"], mwu["median_other"], mwu["p"]), SUM + " + " + D + "ed5_arm_curves.tsv.xz")
    AR = D + "telomere_profile_arms"; ARPY = "scripts/ci/telomere_profile_arms.py"; CUT = A.grab(ARPY, r"^CUT = (\d+)", int); MINBP = A.grab(ARPY, r'"--min-bp", type=int, default=(\d+)', int)
    tg = {r["zone_kb"]: r for r in A.tsv(AR + ".tipgene.tsv")}; tw, tb = tg[f"0-{CUT}"], tg[f"{CUT}-500"]; f2 = lambda v: f"{float(v):.2f}"
    fact("the per-arm test has the same tip-gene and other arms in both zones", (tw["tip_arms"], tw["other_arms"]) == (tb["tip_arms"], tb["other_arms"]), AR + ".tipgene.tsv")
    A.need(G, P, f"The {tb['tip_arms']} tip-gene arms with a measurable ratio have a median paralogous/allelic divergence ratio of {f2(tb['median_tip'])} against {f2(tb['median_other'])} for the {tb['other_arms']} other arms beyond {CUT} kb of the telomere (Mann-Whitney p = {f2(tb['mann_whitney_p'])}), and of {f2(tw['median_tip'])} against {f2(tw['median_other'])} within {CUT} kb (p = {f2(tw['mann_whitney_p'])})", AR + ".tipgene.tsv")
    A.need(G, P, f"We detect no association between a gene at the tip and how homogenized an arm is, but the ratio of the two medians (tip-gene arms over other arms) beyond {CUT} kb, {f2(tb['ratio_of_medians'])}, has a {A.lit(95, A.EXEMPT[4])}% bootstrap interval of {f2(tb['ratio_ci95_low'])} to {f2(tb['ratio_ci95_high'])}", AR + ".tipgene.tsv")
    A.need(G, P, f"but the interval of the ratio between the two groups of arms ({f2(tb['ratio_ci95_low'])} to {f2(tb['ratio_ci95_high'])} beyond {CUT} kb) does not exclude an effect", AR + ".tipgene.tsv")
    A.need(G, P, f"The interval of the ratio of the two medians is the percentile interval of {A.grab(ARPY, r'BOOT = ([0-9]+)', int):,} bootstrap samples of the arms within each group", ARPY)
    fact("neither tip-gene test is significant at 0.05 and the interval of the ratio of medians includes 1 in both zones", all(float(r["mann_whitney_p"]) > 0.05 and float(r["ratio_ci95_low"]) < 1 < float(r["ratio_ci95_high"]) for r in (tw, tb)), AR + ".tipgene.tsv")

    # ---- Results: alignability and the excluded zone
    al = [r for r in A.tsv(ALN) if r["set"] == TAG and r["rule"] == "target"]; near = [r for r in al if r["bin_kb"] == f"{NEAR}-{NEAR + ABIN}"]; far = [r for r in al if r["bin_kb"] == f">={FAR}"]
    fact("two CHM13 windows (9p and 9q) in each bin of the alignability table", len(near) == len(far) == 2, ALN)
    ab = lambda rows, c: [float(r[c]) for r in rows]; fy = {round(v, -3) for v in ab(far, "median_target_span_bp")}; fact("the median target span of the far records rounds to one value, 50,000 bp", len(fy) == 1, ALN)
    # the per-arm ratios of Extended Data Fig. 6, within and beyond CUT kb
    arow = [r for r in A.tsv(AR + ".tsv") if "NA" not in (r[f"ratio_0-{CUT}kb"], r[f"ratio_{CUT}-500kb"])]; low = sum(float(r[f"ratio_0-{CUT}kb"]) < float(r[f"ratio_{CUT}-500kb"]) for r in arow)
    cmed = {(r["community"], r["zone_kb"]): float(r["ratio_median"]) for r in A.tsv(AR + ".community.tsv") if r["zone_kb"] != "both"}; comm = {r["ChromArm"]: r["Community"] for r in A.tsv(K15)}; c7, par1 = comm["chr13_p"], comm["chrX_p"]
    oth = {c_: v for (c_, z_), v in cmed.items() if z_ == f"{CUT}-500" and c_ not in (c7, par1, "none", "all")}; lo_c, hi_c = min(oth, key=oth.get), max(oth, key=oth.get)
    fact("the acrocentric and PAR1 communities have a median ratio beyond the cut below every other community", max(cmed[(c7, f"{CUT}-500")], cmed[(par1, f"{CUT}-500")]) < min(oth.values()), AR + ".community.tsv")
    A.need(G, P, f"lower within {CUT} kb of the telomere than beyond in {low} of the {len(arow)} arms with a ratio", AR + ".tsv")
    A.need(G, P, f"Beyond {CUT} kb it is close to {one} in the acrocentric short arms ({c7}, median {cmed[(c7, f'{CUT}-500')]:.2f}) and in PAR1 ({par1}, {cmed[(par1, f'{CUT}-500')]:.2f}), and higher in every other community", AR + ".community.tsv")
    A.need(G, P, f"Divergence ratio of each arm within and beyond {CUT} kb of the telomere.", ARPY)
    A.need(G, P, f"within {CUT} kb of the telomere (open circle)", ARPY); A.need(G, P, f"for the {len(arow)} arms with at least {MINBP // 1000} kb aligned in both classes and both zones", AR + ".tsv")
    A.need(G, P, f"and {WORD[sum(r['community'] == 'none' for r in arow)]} arm without a community, are pooled as other", AR + ".tsv")
    A.need(G, P, f"we summed the same counts per arm within and beyond {CUT} kb", ARPY); A.need(G, P, f"within and beyond {CUT} kb of the telomere, between tip-gene arms", ARPY)

    # ---- Methods: the terminal CpG island, GC content and annotatability
    far_iv = [t for t in map(span, ivs) if t[0] >= span(ivs[1])[0]]
    A.need(G, P, f"on the same telomere-first {FLANK} kb flanks used for PHR calling, in the first {w} kb from the junction and in {WORD[len(far_iv)]} intervals between {min(t[0] for t in far_iv)} and {max(t[1] for t in far_iv)} kb", SBATCH + " + " + SUM)
    A.need(G, P, f"exceeded {OE} and GC exceeded {q(100 * GC, 0)}% simultaneously", COMPY)
    oes = [float(med("all", f"{t[0]}-{t[1]}", "cpg_oe")) for t in far_iv]
    fact("the island threshold lies more than twice above the highest median of the bins at 2 kb and beyond", OE > 2 * max(oes))
    A.need(G, P, f"The median CpG observed/expected of these windows is {q(min(oes), 2)}-{q(max(oes), 2)} in the {WORD[len(far_iv)]} intervals between {min(t[0] for t in far_iv)} and {max(t[1] for t in far_iv)} kb, so the threshold lies more than twice above ordinary sequence", SUM)
    nov = [(iv, nwin - comp[("all", iv, "cpg_oe")][2]) for iv in ivs if comp[("all", iv, "cpg_oe")][2] != nwin]; fact("windows without a CpG value: some in the first interval, all with a GC value, and one in the last interval without a GC value either (all N)", [x[0] for x in nov] == [ivs[0], "48-50"] and nov[1][1] == 1 and {iv: comp[("all", iv, "gc")][2] for iv in ivs if comp[("all", iv, "gc")][2] != nwin} == {"48-50": nwin - 1})
    A.need(G, P, f"Statistics were taken over all {nwin:,} windows, except that CpG observed/expected has no value in the {nov[0][1]} windows without a C or without a G in the first {w} kb and that {WORD[nov[1][1]]} window is entirely N at {nov[1][0]} kb, and the island prevalence over all windows of arms other than chrY", SUM + " + " + D + "keep18794.txt.xz")
    A.need(G, P, f"measured from the telomere-proximal end of each of the {nchm} CHM13 windows", D + "keep18794.txt.xz")
    A.need(G, P, f"has an annotated start site within {T5} kb, and we compared the per-arm paralogous/allelic ratio of Extended Data Fig.", SUMPY)

    # ---- Letter, Referee #1 Major point 3: Poisson bound and the exchange-depth ratio R
    ntrans = len(set(re.findall(r"whole_genome_ribbon_runs\.tsv:(\w+):", A.raw("scripts/pedigree/fig5_v131_check/p1/p1_post.sbatch"))))  # runs tables of the transmissions
    conf = A.lit(q(100 * CONF, 0), EX[4]); bound = q(-math.log(1 - CONF) / ntrans, 1)
    A.need(G, L, f"{WORD[ntrans]} transmissions give a Poisson {conf}% upper bound of {bound} detectable event per transmission (-ln {q(1 - CONF, 2)} / {ntrans})", "scripts/pedigree/fig5_v131_check/p1/p1_post.sbatch")
    A.need(G, L, f"the Poisson {conf}% upper bound of {bound} detectable event per transmission", "scripts/pedigree/fig5_v131_check/p1/p1_post.sbatch")
    t = {r["community"]: r for r in A.tsv(D + "tiers.final.tsv")}; TT = D + "tiers.final.tsv"
    fact("the acrocentric short arms (C7) and PAR1 (C15) have a paralogous/allelic ratio of exactly 1", float(t["C7"]["ratio"]) == float(t["C15"]["ratio"]) == 1.0, D + "tiers.final.tsv")
    d_par1 = Decimal(t["C15"]["member_allelic_pct"]); gen = round(float(d_par1) / 100 / (2 * MU), -3)
    A.need(G, L, f"coalesce about {int(gen):,} generations ago, as deep as two alleles there (allelic divergence {q(d_par1, 2)}%)", TT)
    A.need(G, L, f"R is {q(float(t['C7']['ratio']), 2)} where mixing is complete (acrocentric short arms, PAR1)", TT)
    per_arm = [st.median(v) for v in ([r_ for f_, t_, r_ in rows if f_ >= TIP_LO and t_ <= TIP_HI] for rows in byarm.values()) if v]; r_tip = st.median(per_arm)  # per-arm median over the bins inside the telomeric end, then over arms
    fact("the per-arm median over 6-10 kb is the logged value of numbers.final.tsv (R.per-arm median 6-10 kb, 42 arms)", q(r_tip, 2) == A.grab(D + "numbers.final.tsv", rf"R\.per-arm median {TIP_LO}-{TIP_HI} kb\t([\d.]+) \(") and str(len(per_arm)) == A.grab(D + "numbers.final.tsv", rf"R\.per-arm median {TIP_LO}-{TIP_HI} kb\t[\d.]+ \(arms (\d+);"), D + "ed5_arm_curves.tsv.xz" + " + " + D + "numbers.final.tsv")
    r_end = round(float(next(r for r in A.tsv(D + "telomere_profile_arm_pairs.both.tsv") if r["paralogous_divergence_beyond_10kb"] == "all")["ratio_median_within_10kb"]), 2)  # median over pairs of arms within CUT kb
    r_avg = A.grab(D + "numbers.final.tsv", r"div\.paralog_over_allelic \(R average block\)\t([\d.]+)", float)
    weak = max(t, key=lambda c_: float(t[c_]["ratio"])); least = max((c_ for c_ in t if c_ != weak), key=lambda c_: float(t[c_]["ratio"]))
    fact("the community with the largest ratio is C4, which has two arms, and the next is C6", (weak, least, len(t[weak]["arms"].split(","))) == ("C4", "C6", 2), D + "tiers.final.tsv")
    A.need(G, L, f"It is {q(r_end, 2)} within {CUT} kb of the telomere, {q(r_avg, 2)} for the average block and {q(float(t[least]['ratio']), 1)} in the least cohesive community ({least}), and {weak} at {q(float(t[weak]['ratio']), 1)} is a residual pairing of {WORD[len(t[weak]['arms'].split(','))]} arms, not a cohesive group", TT + " + " + D + "ed5_arm_curves.tsv.xz + " + D + "numbers.final.tsv")
    A.need(G, L, f"In simulations of {A.lit('two', EX[4])} loci {one}/(R-{one}) is proportional to the scaled exchange rate, and here it runs from {q(1 / (r_end - 1), 2)} down to {q(1 / (float(t[least]['ratio']) - 1), 3)}", TT + " + " + D + "ed5_arm_curves.tsv.xz")
