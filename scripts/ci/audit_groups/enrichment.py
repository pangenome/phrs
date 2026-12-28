"""Group enrichment: gene content of the PHRs in CHM13, the copy-number-aware gene-ontology enrichment (final PHR set, README step 10),
the family-collapsed test, the matched segmental-duplication control, DUX4/DUX4L copies per haplotype, the zygotic-genome-activation
(ZGA) copy threshold and assembled telomere length per end (Referee #1 minor point 12).

Sources (all of the final set: 38-interval CHM13 PHR BED data/chm13.phrs.final.bed, job 2997034, 18,794 flanks of call w500final33.f773342):
  O  paper_prep/_brainstorming/chm13_copy_enrichment/ontology_final/  MAPPING_COVERAGE.tsv, SUMMARY.json, v7final.log, heatmap/, m9/ (same md5 as scripts/ci/m9_matched_sd_enrichment.*)
  F  scripts/ci/M9_FAMILY_COLLAPSED.{midpoint.tsv,summary.json}, m9_family_collapsed.log (family-collapsed test)
  Z  scripts/ci/zga_dux4_copy_threshold.final.txt and .py (ZGA test with fewer DUX4 copies)
  X  data/audit_sources/enrichment/ (EXACT_TERM_CONTRIBUTORS.final.tsv.gz, final_flank_names.tsv.xz, chm13.phrs.v7_37intervals.bed, MANIFEST.tsv; made by make_enrichment_sources.sh)
  scripts/cladistics/dux4_copies_per_window.tsv, d4z4_xiao2026_read_counts.tsv, compare_d4z4_xiao2026.txt, scripts/ci/telomere_length_by_end.{txt,tsv}"""
import collections, csv, datetime, gzip, hashlib, io, json, math, re, statistics as st
import openpyxl

O = "paper_prep/_brainstorming/chm13_copy_enrichment/ontology_final/"; X = "data/audit_sources/enrichment/"; C = "scripts/ci/"
V7 = "paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v7/"; V6 = "paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v6/"; TR = "paper_prep/_brainstorming/chm13_copy_enrichment/TERM_REPORT.md"
SDP = "paper_prep/_brainstorming/matched_sd_control/final33/chm13_msd_cen_c0.25.pairs.tsv"; DUX = "scripts/cladistics/dux4_copies_per_window.tsv"; XT = "scripts/cladistics/compare_d4z4_xiao2026.txt"
ordinal = lambda n: f"{n}{'th' if 10 <= n % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(n % 10, 'th')}"
long_date = lambda s: (lambda d: f"{d.day} {d.strftime('%B')} {d.year}")(datetime.date.fromisoformat(s))


def run(A):
    zt = (A.ROOT / "scripts/ci/zga_dux4_copy_threshold.py").read_text(); z = re.search(r"N0, K0, A0, C, H = N_IN, K_IN, (\d+), (\d+), (\d+)", zt)
    A.need("enrichment", A.PAPER, f"with a smaller number of DUX4 copies in the PHR target in place of the {z[1]} of CHM13", "scripts/ci/zga_dux4_copy_threshold.py"); A.need("enrichment", A.PAPER, f"applied the global Holm correction over the {int(z[3]):,} tests", "scripts/ci/zga_dux4_copy_threshold.py")
    A.fact("enrichment", "the comparison script with the read counts pairs values as the Methods say", "sorted order" in (A.ROOT / "scripts/cladistics/compare_d4z4_xiao2026.py").read_text() and "closest unused value" in (A.ROOT / "scripts/cladistics/compare_d4z4_xiao2026.py").read_text(), "scripts/cladistics/compare_d4z4_xiao2026.py")
    P, L, G, need, fact = A.PAPER, A.LETTER, "enrichment", A.need, A.fact
    # ---- counts of the V7 run on the final PHR set ------------------------------------------------------------------------------------------------------------------------
    cov = {r["assignment"]: r for r in A.tsv(O + "MAPPING_COVERAGE.tsv")}["midpoint"]; srcc = O + "MAPPING_COVERAGE.tsv"; xs = X + "EXACT_TERM_CONTRIBUTORS.final.tsv.gz"
    summ = json.loads(A.raw(O + "SUMMARY.json")); m9 = json.loads(A.raw(O + "m9/M9_SD_SUMMARY.json")); m9src = O + "m9/M9_SD_SUMMARY.json"; csrc = O + "m9/M9_SD_COMPARISON.tsv"
    for f, g in (("m9sd.log", "log"), ("M9_SD_SUMMARY.json", "summary.json"), ("M9_SD_COMPARISON.tsv", "comparison.tsv")):  # the copies in scripts/ci are the same files
        fact(G, f"scripts/ci/m9_matched_sd_enrichment.{g} is identical to {O}m9/{f}", A.raw(f"{C}m9_matched_sd_enrichment.{g}") == A.raw(O + "m9/" + f), f"{C}m9_matched_sd_enrichment.{g}")
    n_gene, n_phr, n_elig, n_inel = (int(cov[k]) for k in ("raw_physical_copy_rows", "phr_raw_physical_copy_cn", "phr_ontology_eligible_cn", "phr_ontology_ineligible_cn"))
    n_out, n_univ, n_fam = int(cov["nonphr_ontology_eligible_cn"]), int(cov["ontology_eligible_cn"]), int(cov["functional_source_ids_in_eligible_universe"])
    hyp = A.grab(C + "m9_family_collapsed.log", r"hypotheses (\d+)$", int); ph = m9["PHR.midpoint"]; nsup = ph["supported"]
    alpha = A.grab(V7 + "v7_copy_enrichment.py", r"PRIMARY_ALPHA = ([\d.]+)", float); haldane = A.grab(V7 + "v7_copy_enrichment.py", r"fold_ha = \(\(a \+ ([\d.]+)\)", float)
    fact(G, "SUMMARY.json and the M9 summary agree on K, N and the number of supported terms", (summ["K"]["midpoint"], summ["N"], summ["supported"]["midpoint"]) == (ph["K"], ph["N"], nsup), O + "SUMMARY.json")
    fact(G, "eligible + ineligible = PHR copies, PHR + non-PHR eligible = universe = N", n_elig + n_inel == n_phr and n_elig + n_out == n_univ == ph["N"] and ph["K"] == n_elig, srcc)
    # independent recount of the copies from the annotation and the final BED, and of the LOC share among the copies without a term
    iv = collections.defaultdict(list); arm_of = {}
    for l in A.raw("data/chm13.phrs.final.bed").splitlines(): f = l.split("\t"); iv[f[0]].append((int(f[1]), int(f[2]), f[3]))
    genes = []; GFF = "data/chm13v2.0_RefSeq_Liftoff_v5.2.gff3.gz"  # streamed: gzip.decompress of this multi-member file takes minutes
    A.log(f"source {GFF} md5 {hashlib.md5((A.ROOT / GFF).read_bytes()).hexdigest()} (streamed)")
    with gzip.open(A.ROOT / GFF, "rt") as fh:
        for l in fh:
            f = l.split("\t")
            if len(f) > 8 and f[2] == "gene": a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv); genes.append((f"CHM13v2.0|{f[0]}:{f[3]}-{f[4]}|{f[6]}|{a['ID']}", f[0], (int(f[3]) - 1 + int(f[4])) // 2, a.get("gene_name", a.get("gene", ""))))
    lv = O + "v7final.log"; n_raw = len(genes); span = lambda c: (lambda ch, x: (ch, int(x.split("-")[0]) - 1, int(x.split("-")[1])))(*c.split("|")[1].split(":"))
    drop = {a: (b, c) for a, b, c in re.findall(r"  dropped (\S+) kept (\S+) source (\S+)", A.raw(lv))}; half = lambda a, b: a[0] == b[0] and 2 * (min(a[2], b[2]) - max(a[1], b[1])) >= min(a[2] - a[1], b[2] - b[1])
    A.log(f"{GFF}: {n_raw} gene records, {len(drop)} dropped as second records of one gene on the same DNA")
    fact(G, "one copy per stretch of DNA: every dropped record is in the annotation, is not a kept one and overlaps the kept one by at least half of the shorter", set(drop) <= {g[0] for g in genes} and not set(drop) & {k for k, _ in drop.values()} and all(half(span(a), span(b)) for a, (b, _) in drop.items()), lv)
    genes = [g for g in genes if g[0] not in drop]; dphr = [a for a in drop if any(s <= (span(a)[1] + span(a)[2]) // 2 < e for s, e, _ in iv.get(span(a)[0], []))]
    ex = next(a for a in drop if a.endswith("|SEPTIN14P11")); need(G, P, f"for example SEPTIN14P11 and SEPTIN14P22 on opposite strands of {span(ex)[0]}:{span(ex)[1] + 1:,}-{span(ex)[2]:,}", lv)
    fact(G, "the example pair has the same coordinates and opposite strands", drop[ex][0].split("|")[1] == ex.split("|")[1] and drop[ex][0].split("|")[2] != ex.split("|")[2] and "SEPTIN14P22" in drop[ex][0], lv)
    need(G, P, f"overlap by at least half of the shorter one, which leaves {n_raw - len(drop):,} copies", lv)
    mid = [g for g in genes if any(s <= g[2] < e for s, e, _ in iv.get(g[1], []))]
    led = list(csv.DictReader(io.StringIO(A.raw(xs)), delimiter="\t")); own = {r["copy_id"]: r for r in led if r["v7_midpoint_partition"] == "PHR"}
    fact(G, "annotation recount: gene records and copies with a midpoint in the final BED equal MAPPING_COVERAGE, and the ledger copies are among them", (len(genes), len(mid), len(own)) == (n_gene, n_phr, n_elig) and set(own) <= {g[0] for g in mid}, xs)
    inel = [g for g in mid if g[0] not in own]; loc = sum(g[3].startswith("LOC") for g in inel); loc_pct = round(100 * loc / len(inel))
    fact(G, "the copies without a term are the complement of the ledger copies in the PHR copies", len(inel) == n_inel, xs); fact(G, "more than half of the copies without a term are LOC loci", 2 * loc > len(inel), xs)
    fams = collections.Counter(r["functional_source_symbol"] for r in own.values()); fact(G, "the families of the ledger copies are the M9 target families", len(fams) == ph["target_families"], xs)
    dom = list(ph["dominant_family_terms"]); top = {k.split(" (")[0]: v for k, v in ph["top_target_families"].items()}; eight = [k for k in top if k in dom]
    fact(G, "the families that are the largest contributor to a term are among the 12 largest PHR families, and the ledger counts equal the M9 counts", set(dom) <= set(top) and len(eight) == len(dom) and all(fams[k] == top[k] for k in dom), m9src)
    names = ", ".join(eight[:-1]) + " and " + eight[-1]; n8 = sum(top[k] for k in eight)
    # ---- family-collapsed test ---------------------------------------------------------------------------------------------------------------------------------------
    fs = json.loads(A.raw(C + "M9_FAMILY_COLLAPSED.summary.json")); fr = A.tsv(C + "M9_FAMILY_COLLAPSED.midpoint.tsv"); fsrc = C + "M9_FAMILY_COLLAPSED.midpoint.tsv"; fsj = C + "M9_FAMILY_COLLAPSED.summary.json"
    fm, fa, fo = fs["midpoint.target_copies"], fs["midpoint.any_copy"], fs["overlap.target_copies"]; fq = min(fr, key=lambda r: float(r["target_copies_bh_q"]))
    fact(G, "the family-collapsed run reproduced the final-set V7 run on the final BED", A.grab(C + "m9_family_collapsed.log", r"regression (PASS): copy-level results equal the published final-set V7 TERM_RESULTS, \d+ supported terms") == "PASS" and A.grab(C + "m9_family_collapsed.log", r"chm13.phrs.final.bed: (\d+) intervals", int) == len(A.raw("data/chm13.phrs.final.bed").splitlines()), C + "m9_family_collapsed.log")
    fact(G, "family-collapsed: one row per copy-level supported term, none supported by either rule", len(fr) == nsup == fm["copy_supported"] and fm["supported"] == fa["supported"] == 0 and all(r["target_copies_supported"] == r["any_copy_supported"] == "0" for r in fr), fsrc)
    fact(G, "family-collapsed: the smallest q is the same in both rules, and its term is regulation of binding, also the only term supported by the overlap rule", min(float(r["any_copy_bh_q"]) for r in fr) == float(fq["target_copies_bh_q"]) and fq["term_name"] == "regulation of binding" and len(fo["supported_terms"]) == fo["supported"] == 1 and fo["supported_terms"][0].split("|")[3] == fq["term_name"], fsrc)
    fact(G, "N and K of the family-collapsed test equal the MAPPING_COVERAGE and ledger counts", (fm["N_families"], fm["K_target_families"]) == (n_fam, len(fams)), fsj)
    spf_row = next(r for r in fr if r["term_id"] == "GO:0007286" and r["relation"] == "direct")
    # ---- matched duplication control ---------------------------------------------------------------------------------------------------------------------------------
    cmp = A.tsv(csrc); sym = [r for r in cmp if r["PHR_survive_leaveout_sym"] == "1"]; ct, sd, sdp, pv = m9["SD_CTRL.midpoint"], m9["PHR_vs_SD_CTRL"], m9["PHR_vs_SD_PHR"], m9["SD_PHR.midpoint"]
    by = lambda tid, rel: next(r for r in cmp if r["term_id"] == tid and r["relation"] == rel); spe, zga = by("GO:0007286", "direct"), by("R-HSA-9819196", "direct")
    loci, cls = {}, collections.Counter()
    for r in A.tsv(SDP):
        if r["set"] == "control":
            for s in "AB":
                k = (r["chr" + s], int(r["start" + s]), int(r["end" + s]))
                if k not in loci: loci[k] = r["class" + s]; cls[r["class" + s]] += 1
    shr = [r for r in cmp if r["PHR_supported"] == r["SD_CTRL_supported"] == "1"]; shn = A.grab(P, r"PHR\s+terms\s+are\s+among\s+them\s+\(([^)]+)\)"); shn = " ".join(shn.split())
    fact(G, "the terms shared with the control duplications are the ones named in the text, none with the same leading family, and they are as many as the summary says", {r["term_name"] for r in shr} == set(re.split(r", | and ", shn)) and len(shr) == sd["shared"] and sd["shared_same_largest_family"] == 0 and all(r["PHR_largest_family"] != r["SD_CTRL_largest_family"] for r in shr), csrc)
    fact(G, "the one term that survives the removal of its largest family is the same under both rules", [r["term_id"] for r in cmp if r["PHR_survive_leaveout_m9"] == "1"] == [r["term_id"] for r in sym] and len(sym) == ph["leaveout_m9_survive"] == ph["leaveout_sym_survive"] == 1, csrc)
    sd_mb = sum(e - s for _, s, e in loci) / 1e6; n_sdphr = len({(r["chr" + s], r["start" + s], r["end" + s]) for r in A.tsv(SDP) if r["set"] == "PHR" for s in "AB"}); lg = O + "m9/m9sd.log"
    fact(G, "control loci: intervals, bases and classes of the pairs table equal the target logged by the M9 run, and so do the PHR-overlapping loci", (A.grab(lg, r"target SD_CTRL: (\d+) intervals", int), A.grab(lg, r"target SD_CTRL: \d+ intervals, (\d+) bp", int), A.grab(lg, r"target SD_PHR: (\d+) intervals", int)) == (len(loci), sum(e - s for _, s, e in loci), n_sdphr), lg)
    fact(G, "the spermatid copies in the control duplications are all SEPTIN14 copies and the global Holm P is above the threshold", spe["SD_CTRL_largest_family"] == "SEPTIN14" and spe["SD_CTRL_a"] == spe["SD_CTRL_largest_family_copies"] and float(spe["SD_CTRL_holm"]) > alpha, csrc)
    fact(G, "no DUX4-dominated PHR term and no spermatid term is supported in the control duplications", all(r["SD_CTRL_supported"] == "0" for r in cmp if r["PHR_supported"] == "1" and r["PHR_largest_family"] == "DUX4") and spe["SD_CTRL_supported"] == "0", csrc)
    cop = lambda fam: {int(r["SD_CTRL_largest_family_copies"]) for r in cmp if r["SD_CTRL_largest_family"] == fam}; fact(G, "control duplications: one copy count for DUX4 and one for DUXA, as largest family of a term", len(cop("DUX4")) == len(cop("DUXA")) == 1, csrc); d4c, dac = cop("DUX4").pop(), cop("DUXA").pop()
    # ---- the terms of the PHR run ------------------------------------------------------------------------------------------------------------------------------------
    spf, spa = round(float(spe["PHR_fold"])), int(spe["PHR_a"]); sept = [r for r in led if r["term_id"] == "GO:0007286" and r["relation"] == "direct" and r["v7_midpoint_count_cell"] == "a_T"]
    ivs = collections.defaultdict(list); nloc = 0  # a locus is a set of overlapping copy intervals on one chromosome
    for r in sept: ivs[r["seqid"]].append((int(r["start0"]), int(r["end0"])))
    for c, v in ivs.items():
        end = -1
        for s, e in sorted(v):
            nloc += s >= end; end = max(end, e)
    fact(G, "the spermatid copies are the SEPTIN14 copies of the table, one row per copy", len(sept) == spa == len({r["copy_id"] for r in sept}) and {r["functional_source_symbol"] for r in sept} == {"SEPTIN14"}, xs)
    spg = by("GO:0007283", "ancestor"); fact(G, "spermatogenesis is enriched through the same SEPTIN14 copies, and each of them lies on its own chromosome", spg["term_name"] == "spermatogenesis" and spg["PHR_supported"] == "1" and spg["PHR_a"] == spe["PHR_a"] and spg["PHR_largest_family"] == "SEPTIN14" and spg["PHR_n_families"] == "1" and spa == nloc == len(ivs), csrc)
    dux = [r for r in own.values() if r["functional_source_symbol"] == "DUX4"]; dux_chr = collections.Counter(r["seqid"] for r in dux)
    fact(G, "all ZGA copies of the PHRs are DUX4 copies", int(zga["PHR_a"]) == len(dux) and zga["PHR_largest_family"] == "DUX4" and zga["PHR_largest_family_copies"] == zga["PHR_a"], csrc)
    # community of the SEPTIN14 copies (754-seed partition, arm of the PHR that holds the copy midpoint)
    asg = {r["ChromArm"]: r["Community"] for r in A.tsv("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")}; cc = collections.Counter(); cd = collections.defaultdict(set); fc = collections.defaultdict(set)
    for r in own.values():
        m = (int(r["start0"]) + int(r["end0"])) // 2; arm = next(a for s, e, a in iv[r["seqid"]] if s <= m < e); fc[r["functional_source_symbol"]].add(asg[arm])
        if r["functional_source_symbol"] == "SEPTIN14": cc[asg[arm]] += 1
        if r["functional_source_symbol"] in ("DDX11", "WASHC1"): cd[r["functional_source_symbol"]].add(asg[arm])
    ranked = sorted(cc, key=lambda c: (-cc[c], int(c[1:]))); big = [c for c in ranked if cc[c] == cc[ranked[0]]]; rest = sorted((c for c in ranked if c not in big), key=lambda c: int(c[1:]))
    wash = sorted(cd["DDX11"] | cd["WASHC1"], key=lambda c: int(c[1:]))
    # ---- DUX4/DUX4L copies per haplotype ----------------------------------------------------------------------------------------------------------------------------
    keep = set(A.raw(X + "final_flank_names.tsv.xz").splitlines()); n_flank = len(keep) - 1; hap = collections.defaultdict(dict); win = [l.split("\t") for l in A.raw(DUX).splitlines()]
    for w, arm, n in win:
        if w in keep: h = "#".join(w.split("#")[:2]); hap[h][arm] = hap[h].get(arm, 0) + int(n)
    arm4, arm10 = [[v[a] for v in hap.values() if a in v] for a in ("chr4_qarm", "chr10_qarm")]; both = [v["chr4_qarm"] + v["chr10_qarm"] for v in hap.values() if len(v) == 2]; chm = hap["CHM13#0"]
    fact(G, "CHM13 carries the same number of DUX4/DUX4L copies on 4q and 10q, above both haplotype medians", chm["chr4_qarm"] == chm["chr10_qarm"] > max(st.median(arm4), st.median(arm10)), DUX)
    z = A.raw(C + "zga_dux4_copy_threshold.final.txt"); zs = C + "zga_dux4_copy_threshold.final.txt"; zl = lambda d, c: re.search(rf"^D {d}\tfold ([\d.]+)\tp \S+\tHolm ([\d.e+-]+)$", z, re.M).group(c)
    Ds = [int(x) for x in A.grab(C + "zga_dux4_copy_threshold.py", r"for a in \(([\d, ]+)\)").split(",")]; thr = A.grab(zs, r"smallest D with global Holm <= 0.05: (\d+)", int)
    fact(G, "ZGA log: the haplotype counts recomputed from the table and the final flanks equal its last line", re.search(r"haplotypes with both 4q and 10q flanks (\d+) of (\d+); 4q \+ 10q DUX4 copies median ([\d.]+), min (\d+), max (\d+); below \d+: (\d+)", z).groups() == (str(len(both)), str(len(hap)), f"{st.median(both):.1f}", str(min(both)), str(max(both)), "0"), zs)
    fact(G, "ZGA log: D = number of DUX4 PHR copies, K = number of PHR copies and N = number of copies of the run, and the fold of the table agrees", tuple(map(int, re.search(r"check: CHM13 \(D = (\d+), K = (\d+), N = (\d+)\)", z).groups())) == (len(dux), n_elig, n_univ) and float(zl(len(dux), 1)) == round(float(zga["PHR_fold"]), 1), zs)
    fact(G, "ZGA: the Holm P is above the threshold one copy below it and at or below it at the threshold, and every haplotype carries at least the threshold", float(zl(thr - 1, 2)) > alpha >= float(zl(thr, 2)) and min(both) >= thr, zs)
    dmed, dmin = max(d for d in Ds if d <= st.median(both)), min(both)
    # ---- Xiao et al.: the pairing of compare_d4z4_xiao2026.py, on the final flanks -------------------------------------------------------------------------------------------
    ours = collections.defaultdict(list)
    for w, arm, n in win:
        if w in keep: ours[(w.split("#")[0], arm)].append(int(n))
    diff, ind = [], set()
    for r in A.tsv("scripts/cladistics/d4z4_xiao2026_read_counts.tsv"):
        x = sorted(int(v) for v in r["full_units"].split(",")); o = sorted(ours[(r["sample"], r["arm_type"])]); ind.add(r["sample"])
        if not o: raise SystemExit(f"no window for {r['sample']} {r['arm_type']} in the final flanks")
        if len(x) == len(o): pr = list(zip(x, o))
        else:
            few, many = (x, o) if len(x) < len(o) else (o, x); left, pr = list(many), []
            for v in few: w = min(left, key=lambda u: abs(u - v)); left.remove(w); pr.append((v, w) if few is x else (w, v))
        diff += [b - a for a, b in pr]
    n_arr, n_ind, n_in1 = len(diff), len(ind), sum(abs(v) <= 1 for v in diff)
    fact(G, "the pairing, on the final flanks, gives the counts of the log line of compare_d4z4_xiao2026.py", A.grab(XT, r"# (\d+ arrays in \d+ individuals)") == f"{n_arr} arrays in {n_ind} individuals" and A.grab(XT, r"within 1 unit (\d+)", int) == n_in1, XT)
    # ---- the final PHR set against the frozen release (letter, major point 9) -------------------------------------------------------------------------------------------------
    old = {(f[0], int(f[1])): int(f[2]) - int(f[1]) for f in (l.split("\t") for l in A.raw(X + "chm13.phrs.v7_37intervals.bed").splitlines())}
    new = {(f[0], int(f[1])): int(f[2]) - int(f[1]) for f in (l.split("\t") for l in A.raw("data/chm13.phrs.final.bed").splitlines())}
    kb = lambda d, c: next(v for (ch, s), v in d.items() if ch == c and s < 1e7) // 1000
    c0, c1, e0, e1, pgain = map(int, re.search(r"midpoint: PHR copies all (\d+) -> (\d+), eligible (\d+) -> (\d+); gained (\d+) ", A.raw(lv)).groups()); s0 = A.grab(V7 + "FINAL_V7_REPORT.md", r"supports \*\*(\d+) exact midpoint term rows", int)
    c0, e0 = c0 + len(dphr), e0 + len(dphr)  # the reviewed manuscript counted these records too
    fact(G, "the final run's copy counts are the MAPPING_COVERAGE counts, and every PHR term is recovered by the duplications that overlap PHRs", (c1, e1) == (n_phr, n_elig) and sdp["shared"] == sd["PHR_supported"], lv)
    gained = {A.grab(lv, rf"midpoint gained CHM13v2.0\|{c}:[^|]*\|[+-]\|(\w+) eligible", str): int(c[3:]) for c in ("chr8", "chr17")}
    fact(G, "the frozen and the final PHR BED differ on 8p and 17p by a longer interval, and 8p and 17p are the arms of the two gained copies", all(new[k] > old[k] for k in old if k[0] in ("chr8", "chr17") and k[1] < 1e7) and pgain == len(gained), X + "chm13.phrs.v7_37intervals.bed")
    # ---- assembled telomere length per end (minor point 12) ----------------------------------------------------------------------------------------------------------------
    T = C + "telomere_length_by_end.txt"; tt = A.tsv(C + "telomere_length_by_end.tsv"); tg = lambda rx, c=str: A.grab(T, rx, c); sp_ = r"Spearman\(median telomere length, closest-paralog/allelic ratio\) = ([\d.]+), permutation p = ([\d.]+)"
    n35, r35 = tg(r"without acrocentric p, X and Y: (\d+) arms", int), tg(rf"without acrocentric p, X and Y: \d+ arms; {sp_}", float)
    TBS = "scripts/ci/telomere_length_community_bootstrap.txt"; bl, blo, bhi = re.search(r"^without acrocentric p, X and Y: \d+ ends in .*?, (\d+)% ([-\d.]+) to ([-\d.]+) \(", (A.ROOT / TBS).read_text(), re.M).groups(); ci35 = f"{bl}% interval {float(blo):.2f} to {float(bhi):.2f} from a bootstrap over communities"
    r44 = tg(rf"all arms with a ratio: \d+ arms; {sp_}", float); n39 = tg(r"ranks among (\d+) arms", int); rk = {m.group(1): int(m.group(2)) for m in re.finditer(r"(chr\d+_[pq]) (\d+)", tg(r"(ranks among .*)$"))}; lo = [rk[a] for a in ("chr4_q", "chr12_q", "chr3_p")]
    acro = lambda a: a in ("chr13_p", "chr14_p", "chr15_p", "chr21_p", "chr22_p") or a.startswith(("chrX", "chrY"))
    fact(G, "the telomere table has the 39 ends without acrocentric short arms and sex chromosomes, and 12p is the shortest of them", sum(not acro(r["arm"]) for r in tt) == n39 and min((r for r in tt if not acro(r["arm"])), key=lambda r: int(r["median_telomere_bp"]))["arm"] == "chr12_p" and rk["chr12_p"] == 1, C + "telomere_length_by_end.tsv")
    fact(G, "the interval of the correlation of telomere length with the exchange ratio includes 0", float(blo) < 0 < float(bhi), TBS)

    # ---- paper: Results, Functional enrichment ------------------------------------------------------------------------------------------------------------------------
    s9 = srcc + " + " + xs; sp9 = A.tsv(SDP); n_pair, n_used = len({r["phr_pair"] for r in sp9 if r["set"] == "PHR"}), len({r["phr_pair"] for r in sp9 if r["set"] == "control"}); six = ("DUX4", "WBP1L", "SEPTIN14", "DDX11", "WASHC1", "RPL23A"); hold = set().union(*(fc[f] for f in six)); fact(G, "DUX4 copies lie in one community, WBP1L copies in two and the copies of the other four families in five each", [len(fc[f]) for f in six] == [1, 2, 5, 5, 5, 5] and fc["DUX4"] == {"C1"}, xs)
    need(G, P, f"In CHM13, the PHRs of {A.WORD[len(hold)]} of the {len(set(asg.values()))} communities hold copies of at least one of the {A.WORD[len(six)]} families behind the classes of the figure: DUX4 is in those of {next(iter(fc['DUX4']))} only, WBP1L in those of {A.WORD[len(fc['WBP1L'])]} communities, and SEPTIN14, DDX11, WASH and RPL23A in those of {A.WORD[len(fc['RPL23A'])]} each", xs + " + data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv + data/chm13.phrs.final.bed")
    need(G, P, f"Of the {n_phr} gene copies whose midpoints fall in a PHR, {n_inel} carry no GO or Reactome term and cannot enter the test at all, over half of them uncharacterized \\textttLOC loci", s9)
    rel_ = [r for r in own.values() if r["own_annotation_id"] != r["functional_source_id"]]; rb = collections.Counter("pseudogene" if "pseudogene" in r["gene_biotype"] else r["gene_biotype"] for r in rel_); fact(G, "the copies with the terms of a related gene are pseudogenes and one long non-coding RNA", set(rb) == {"pseudogene", "lncRNA"} and rb["lncRNA"] == 1, xs)
    need(G, P, f"The result therefore rests on the {n_elig} annotated copies. For {len(rel_)} of them ({rb['pseudogene']} pseudogenes and one long non-coding RNA) the terms are those of the functional gene that NCBI Gene relates to the copy, so the functions named below are those of its family", xs); need(G, L, f"For {len(rel_)} of the {n_elig} annotated copies ({rb['pseudogene']} pseudogenes and one long non-coding RNA) the terms are those of the functional gene that NCBI Gene relates to the copy", xs)
    need(G, P, f"The {n_elig} copies derive from only {len(fams)} gene families, and the {A.WORD[len(eight)]} that are the largest contributor to at least one enriched term ({names}) contribute {n8}", xs + " + " + m9src)
    need(G, P, f"{ph['single_family_terms']} of the {nsup} significantly enriched terms draw every one of their copies from a single family, and removing each term's largest contributing family from the PHR copies leaves {A.WORD[ph['leaveout_m9_survive']]} of the {nsup} significant ({sym[0]['term_id']}, {sym[0]['term_name']}, led by {sym[0]['PHR_largest_family']}), whether or not we also remove it from the genome background", m9src)
    need(G, P, f"Counting each family once ({fm['K_target_families']} families with a PHR copy among the {fm['N_families']:,} annotated families, a family counted for a term if one of its PHR copies carries it) leaves none of the {fm['copy_supported']} significant (smallest within-collection q={float(fq['target_copies_bh_q']):.2f})", fsrc)
    need(G, P, f"we repeated the test with {len(loci)} segmental duplications away from chromosome ends, matched to the PHR duplications on identity, length and copy number ({n_used} of the {n_pair} PHR duplication pairs have a match), as the target", SDP)
    need(G, P, f"These control duplications carry {ct['K']} annotated copies and support {ct['supported']} terms, and only {sd['shared']} of the {sd['PHR_supported']} PHR terms are among them ({shn}), each with a different leading family in the two sets", m9src)
    need(G, P, f"CHM13 carries {chm['chr4_qarm']} copies on each of 4q and 10q ({dux_chr['chr4']} and {dux_chr['chr10']} inside the PHRs", DUX + " + " + xs)
    need(G, P, f"above the haplotype medians of {st.median(arm4):.0f} and {st.median(arm10):.0f}, and an assembly with short arrays would carry the same terms on fewer copies", DUX)
    need(G, P, f"stays significant after the global Holm correction down to {thr} copies, and every one of the {len(both)} haplotypes with both ends assembled carries at least {dmin} at 4q and 10q together (median {st.median(both):.0f})", zs)
    need(G, P, f"A recurrent WASH/DDX11 module spans {A.WORD[len(wash)]} communities ({', '.join(wash[:-1])} and {wash[-1]})", xs + " + data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv + data/chm13.phrs.final.bed")
    need(G, P, f"The direct GO term spermatid development is enriched {spf}-fold relative to the rest of the genome and is carried by {spa} SEPTIN14-associated PHR copies from a single family, one on each of {len(ivs)} chromosomes, and the broader term spermatogenesis is enriched through the same copies", csrc + " + " + xs)
    need(G, P, f"SEPTIN14 copies alone carry the direct term spermatid development in both sets, {spe['PHR_a']} of the {spe['PHR_K']} annotated copies in PHRs and {spe['SD_CTRL_a']} of {spe['SD_CTRL_K']} in the control duplications (fold {float(spe['SD_CTRL_fold']):.1f}, within-family q={float(spe['SD_CTRL_bh_q']):.3g})", csrc)
    fact(G, "SEPTIN14 is the only family behind the direct term spermatid development in the PHRs and in the control duplications", all(spe[f"{x}_largest_family"] == "SEPTIN14" and spe[f"{x}_n_families"] == "1" and spe[f"{x}_largest_family_copies"] == spe[f"{x}_a"] for x in ("PHR", "SD_CTRL")), csrc)
    bt = collections.Counter(); bp = collections.Counter(); kind = lambda b: "pseudogene" if "pseudogene" in b else "protein" if b == "protein_coding" else "noncoding" if b in ("lncRNA", "miRNA", "misc_RNA", "ncRNA", "snRNA", "snoRNA", "tRNA", "rRNA") else "other"
    with gzip.open(A.ROOT / GFF, "rt") as fh:
        for l in fh:
            f = l.split("\t", 8)
            if len(f) == 9 and f[2] == "gene" and f"CHM13v2.0|{f[0]}:{f[3]}-{f[4]}|{f[6]}|" + re.search(r"(?:^|;)ID=([^;\n]+)", f[8])[1] not in drop:
                k = kind(re.search(r"gene_biotype=([^;\n]+)", f[8])[1]); bt[k] += 1; bp[k] += any(a < int(f[4]) and int(f[3]) - 1 < b for a, b, _ in iv.get(f[0], []))
    ngp, nga = sum(bp.values()), sum(bt.values()); fact(G, "the genes in PHRs are pseudogenes, non-coding RNAs or protein-coding genes only", bp["other"] == 0, GFF); p0 = lambda x, n: f"{100 * x / n:.0f}%"
    need(G, P, f"of the {ngp} annotated genes that overlap the CHM13 PHRs, {bp['pseudogene']} ({p0(bp['pseudogene'], ngp)}) are pseudogenes, {bp['noncoding']} ({p0(bp['noncoding'], ngp)}) non-coding RNAs and {bp['protein']} ({p0(bp['protein'], ngp)}) protein-coding, against {p0(bt['pseudogene'], nga)} pseudogenes and {p0(bt['protein'], nga)} protein-coding among all {nga:,} genes", GFF)
    need(G, P, f"which hold {A.WORD[d4c]} DUX4 and {A.WORD[dac]} DUXA copies", csrc)
    need(G, P, f"are concentrated in communities {big[0]} and {big[1]} ({A.WORD[cc[big[0]]]} copies each), with additional copies in communities {', '.join(rest[:-1])} and {rest[-1]}", xs + " + data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv + data/chm13.phrs.final.bed")
    # ---- paper: Methods ----------------------------------------------------------------------------------------------------------------------------------------------------
    ig = lambda rx: A.grab(V6 + "INPUT_MANIFEST.tsv", rx); rl = A.grab(TR, r"Reactome version \d+ \((\d{4}-\d\d-\d\d);")
    g2go, gob, rel, gi = long_date(ig(r"ncbi_gene2go_human_(\d{4}-\d\d-\d\d)")), long_date(ig(r"go-basic_(\d{4}-\d\d-\d\d)")), ig(r"reactome_v(\d+)_ncbi"), long_date(ig(r"gene_info_(\d{4}-\d\d-\d\d)"))
    hm = O + "heatmap/functional_component_arm_matrix.tsv"; hr = A.tsv(hm); arms = {(r["chrom_arm"], r["community"]) for r in hr}; comm = {c for a, c in arms if c != "NO_SIGNAL_ARM"}; harm = len({a for a, c in arms if c != "NO_SIGNAL_ARM"})
    need(G, P, f"v5.2 annotation ({n_raw:,} gene records)", GFF)
    A.exempt(P, "so a gene present at 20 positions counted as 20 copies rather than one collapsed family entry", A.EXEMPT[4])
    need(G, P, f"{n_phr} gene copies have midpoints inside PHRs, and {n_elig} of them carry at least one usable term, the remaining {n_inel} having no GO or Reactome assignment ({loc_pct}% of those are uncharacterized \\textttLOC loci)", s9)
    need(G, P, f"K = {n_elig} was tested across {hyp:,} term-by-set combinations, with the copy-number-aware background described above, and {nsup} terms passed", srcc)
    need(G, P, f"Of those {nsup} terms, {ph['single_family_terms']} draw every copy from a single gene family", m9src)
    need(G, P, f"N={fm['N_families']:,} families with an annotated copy, K={fm['K_target_families']} families with a copy whose midpoint lies in a PHR", fsj)
    need(G, P, f"NCBI human gene2go snapshot of {g2go}, propagated through the go-basic release of {gob}", V6 + "INPUT_MANIFEST.tsv")
    need(G, P, f"release {rel} ({long_date(rl)}), and the NCBI Gene registry snapshots were dated {gi}", V6 + "INPUT_MANIFEST.tsv + " + TR)
    need(G, P, f"fixed the full set of {hyp:,} database, annotation-level and term combinations", C + "m9_family_collapsed.log")
    need(G, P, f"giving a fixed universe of N={n_univ:,} copies", srcc)
    need(G, P, f"which placed K={n_elig} copies in PHRs and {n_out:,} outside", srcc)
    need(G, P, f"A further {n_inel} of the {n_phr} copies with midpoints in PHRs had no confident annotation", srcc)
    need(G, P, f"(both raw and with {haldane} added to each cell, the Haldane-Anscombe correction", V7 + "v7_copy_enrichment.py")
    need(G, P, f"Holm across all {hyp:,} tests, calling a term enriched when its within-family q≤{alpha} and global Holm-adjusted P≤{alpha}", V7 + "v7_copy_enrichment.py + " + C + "m9_family_collapsed.log")
    nosig = {r["chrom_arm"] for r in hr if r["community"] == "NO_SIGNAL_ARM"}; fact(G, "the PHR-free arms of the heatmap hold no copies", all(float(r["copy_burden"]) == 0 for r in hr if r["chrom_arm"] in nosig), hm)
    need(G, P, f"The {A.WORD[len(nosig)]} PHR-free arms are appended at right under a grey ``no PHR signal'' header and hold no copies", hm)
    c38 = {l.split("\t")[3].strip() for l in A.raw("data/chm13.phrs.final.bed").splitlines()}; miss = sorted({r["chrom_arm"] for r in hr} - nosig - c38); fact(G, "the columns of the arms that have a PHR in the pangenome and none in CHM13 are empty", all(float(r["copy_burden"]) == 0 for r in hr if r["chrom_arm"] in miss), hm + " + data/chm13.phrs.final.bed"); ms_ = [a.removeprefix("chr").replace("_", "") for a in miss]
    need(G, P, f"CHM13 has no PHR on {', '.join(ms_[:-1])} and {ms_[-1]}, so these columns are empty too", hm + " + data/chm13.phrs.final.bed")
    CD = "paper_prep/_brainstorming/chm13_copy_enrichment/ontology_v7/community_attribution/FUNCTIONAL_CLASS_DEFINITIONS.tsv"; cdef = {r["class_id"]: set(json.loads(r["defining_source_symbols_json"])) for r in A.tsv(CD)}; six = set().union(*cdef.values()); tg_ = collections.defaultdict(set)
    for r in led:
        if r["v7_primary_support"] == "1" and r["v7_midpoint_partition"] == "PHR": tg_[(r["collection"], r["relation"], r["term_id"])].add(r["functional_source_symbol"])
    out_ = [v for v in tg_.values() if not v & six]; fact(G, "the enriched terms of the copy table are the published ones and the six rows are the six defined classes", len(tg_) == nsup and set(cdef) == {r["class_id"] for r in hr}, xs + " + " + CD + " + " + hm)
    need(G, P, f"The {A.WORD[len(cdef)]} rows group {len(tg_) - len(out_)} of the {len(tg_)} significantly enriched ontology terms (the other {len(out_)} come from {' and '.join(sorted(set().union(*out_)))}) into", xs + " + " + CD)
    wbp = sorted(fc["WBP1L"] | fc["CXCL12"], key=lambda c_: int(c_[1:])); fact(G, "WBP1L and CXCL12 copies lie in two communities and RPL23A copies in more", len(wbp) == 2 and len(fc["RPL23A"]) > 2, xs + " + data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv + data/chm13.phrs.final.bed")
    need(G, P, f"associated with WBP1L/CXCL12 ({wbp[0]} and {wbp[1]}) and ribosomal and nucleolar functions associated with RPL23A ({A.WORD[len(fc['RPL23A'])]} communities)", xs + " + data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv + data/chm13.phrs.final.bed")
    colls = {(r["collection"], r["ontology"]) for r in led}; fact(G, "the annotation families of the tests are the three GO namespaces and Reactome", {o for _, o in colls} == {"GO", "Reactome"} and sum(o == "GO" for _, o in colls) == 3, xs)
    need(G, P, f"within each of the {A.WORD[len(colls)]} annotation families (GO biological process, molecular function, cellular component, and Reactome)", xs)
    need(G, P, f"back to the {len(comm)} arm communities and grouped related terms into the {A.WORD[len({r['class_id'] for r in hr})]} functional classes shown in Extended Data", hm)
    need(G, P, f"on a different target: {len(loci)} CHM13 segmental-duplication loci away from chromosome ends ({cls['interstitial']} interstitial, {cls['peri']} pericentromeric, {sd_mb:.1f} Mb)", SDP)
    need(G, P, f"giving K={ct['K']} copies from {ct['target_families']} families", m9src)
    need(G, P, f"the {n_sdphr} segmental-duplication loci that overlap PHRs, run as a target in the same way, recovered all {sdp['shared']} PHR terms among their {pv['supported']}", m9src)
    need(G, P, f"The {harm} PHR-bearing arms are grouped by arm-level PHR community C1-C{len(comm)}", hm)
    # ---- paper: DUX4 copies per haplotype (Results, community structure, and Extended Data legend: same source as the letter) -----------------------------------------------
    dx = lambda m: f"places a median of {st.median(arm4):.0f} DUX4/DUX4L copies{m} on 4q (range {min(arm4)} to {max(arm4)}, {len(arm4)} haplotypes) and {st.median(arm10):.0f} on 10q (range {min(arm10)} to {max(arm10)}, {len(arm10)} haplotypes)"
    need(G, P, dx(", about one per D4Z4 unit,"), DUX); need(G, L, dx(""), DUX)
    for d in (P, L): A.exempt(d, "in line with D4Z4 array sizes on complete chromosome 4 assemblies", A.EXEMPT[3])
    need(G, P, f"with {min(arm4)}-{max(arm4)} (4q) and {min(arm10)}-{max(arm10)} (10q) DUX4/DUX4L copies per haplotype", DUX)
    need(G, P, f"For {n_arr} of these arrays, in {A.WORD[n_ind]} individuals whose complete arrays were also counted on spanning nanopore reads, the two counts agree within one unit in {n_in1}", XT)
    # ---- letter: major point 9 ---------------------------------------------------------------------------------------------------------------------------------------------
    gn = " and ".join(f"{n} on {a}p" for n, a in gained.items())
    need(G, L, f"whose CHM13 PHR on 8p grows from {kb(old, 'chr8')} to {kb(new, 'chr8')} kb and on 17p from {kb(old, 'chr17')} to {kb(new, 'chr17')} kb and takes in {A.WORD[pgain]} more annotated copies ({gn}), and we now count once the genes that the annotation places twice on the same DNA ({len(drop)} records in the genome, {len(dphr)} of them in PHRs), so {c0}, {e0} and {s0} become {n_phr}, {n_elig} and {nsup}", O + "v7final.log + " + X + "chm13.phrs.v7_37intervals.bed + data/chm13.phrs.final.bed + " + V7 + "FINAL_V7_REPORT.md")
    need(G, L, f"Of the {n_phr} gene copies whose midpoints fall in a PHR, {n_inel} carry no Gene Ontology (GO) or Reactome term and cannot enter the test, and over half of these are uncharacterized `LOC` loci", s9)
    need(G, L, f"The {n_elig} annotated copies derive from only {len(fams)} gene families, and {A.WORD[len(eight)]} families contribute {n8} of them. {ph['single_family_terms']} of the {nsup} enriched terms draw every one of their copies from a single family", xs + " + " + m9src)
    sdrop = [a for a in dphr if drop[a][1] == "SEPTIN14"]; need(G, L, f"The {spa + len(sdrop)} SEPTIN14-associated records behind the spermatid development term lie at {nloc} loci, one subtelomere on each of {len(ivs)} chromosomes, because the annotation places two records on the same DNA at {A.WORD[len(sdrop)]} of them. Counted once they are {spa} copies of one family, as the referee says, and the enrichment is {spf}-fold", csrc + " + " + lv)
    need(G, L, f"Holm correction across the {hyp:,} tests and thresholds", C + "m9_family_collapsed.log")
    need(G, L, f"The {n_elig} annotated PHR copies collapse to {fm['K_target_families']} of {fm['N_families']:,} families", fsj)
    need(G, L, f"None of the {nsup} terms survives (smallest within-collection q = {float(fq['target_copies_bh_q']):.2f}, {fq['term_name']}, {fq['target_copies_a']} of the {fq['target_copies_K']} PHR families), {fm['nominal_p05_among_copy_supported']} keep a nominal p ≤ {alpha}, and spermatid development drops to {A.WORD[int(spf_row['target_copies_a'])]} family (p = {float(spf_row['target_copies_p']):.2f})", fsrc)
    oa, ok = re.search(r"a=(\d+)/(\d+)", fo["supported_terms"][0]).groups(); oq = float(re.search(r"q=([\d.]+)", fo["supported_terms"][0]).group(1))
    fact(G, "the overlap rule: its term has the family counts of fo, and the any-copy rule supports no term", int(ok) == fo["K_target_families"] and fa["supported"] == 0, fsj)
    need(G, L, f"with copies assigned by any overlap {fo['supported']} of {fo['copy_supported']} terms survives ({fq['term_name']}, {oa} of {fo['K_target_families']} families, q = {oq:.3f})", fsj)
    fact(G, "the terms that stay significant under the symmetric leave-out are as many as the summary says", len(sym) == ph["leaveout_sym_survive"], csrc)
    need(G, P, f"When we remove each term's largest contributing family from the PHR copies, {A.WORD[len(sym)]} of the {nsup} terms stays significant ({sym[0]['term_id']}, {sym[0]['term_name']}, led by {sym[0]['PHR_largest_family']}), both when we keep the genome background unchanged and when we remove that family from the background as well", m9src)
    need(G, L, f"When we instead remove only each term's largest contributing family from the PHR copies, {A.WORD[len(sym)]} of the {nsup} terms stays significant ({sym[0]['term_id']}, {sym[0]['term_name']}, led by {sym[0]['PHR_largest_family']}), and the same one does when we remove that family from the background as well.", m9src)
    need(G, L, f"on {len(loci)} CHM13 segmental-duplication loci away from chromosome ends ({cls['interstitial']} interstitial, {cls['peri']} pericentromeric, {sd_mb:.1f} Mb)", SDP)
    need(G, L, f"These control duplications carry {ct['K']} annotated copies from {ct['target_families']} families and support {ct['supported']} terms, and only {sd['shared']} of the {sd['PHR_supported']} PHR terms are among them ({shn}), each with a different leading family in the two sets", m9src)
    need(G, L, f"SEPTIN14 copies alone carry the direct term spermatid development in both sets, {spe['PHR_a']} of the {spe['PHR_K']} annotated copies in PHRs and {spe['SD_CTRL_a']} of {spe['SD_CTRL_K']} in the control duplications (fold {float(spe['SD_CTRL_fold']):.1f}, within-family q = {float(spe['SD_CTRL_bh_q']):.3g})", csrc)
    need(G, L, f"which hold {A.WORD[d4c]} DUX4 and {A.WORD[dac]} DUXA copies", csrc)
    need(G, L, f"the {n_sdphr} segmental-duplication loci that overlap PHRs, run as a target in the same way, recover all {sdp['shared']} PHR terms among their {pv['supported']}", m9src)
    dt = A.tsv(C + "m9_phr_vs_control_direct.tsv"); dsig = [r for r in dt if r["significant"] == "1"]; dsrc = C + "m9_phr_vs_control_direct.tsv"; dfam = collections.Counter(r["phr_largest_family"] for r in dsig)
    key = lambda r: (r["collection"], r["relation"], r["term_id"]); cnt = {key(r): (r["PHR_a"], r["PHR_K"], r["SD_CTRL_a"], r["SD_CTRL_K"]) for r in cmp if r["PHR_supported"] == "1"}
    fact(G, "direct test: its terms and copy counts are those of the comparison table, each on a larger share of the PHR copies", {key(r): (r["phr_copies"], r["phr_total"], r["control_copies"], r["control_total"]) for r in dt} == cnt and all(int(r["phr_copies"]) * int(r["control_total"]) > int(r["control_copies"]) * int(r["phr_total"]) for r in dt), dsrc + " + " + csrc)
    dp, dh = [], 0  # exact tail and Holm recomputed with integers
    for r in dt:
        a, K, b, M = (int(r[k]) for k in ("phr_copies", "phr_total", "control_copies", "control_total")); dp.append((sum(math.comb(K, i) * math.comb(M, a + b - i) for i in range(a, min(K, a + b) + 1)) / math.comb(K + M, a + b), r["significant"]))
    dp.sort(); hs = []
    for i, (p, s) in enumerate(dp): dh = max(dh, p * (len(dp) - i)); hs.append((dh <= alpha) == (s == "1"))
    fact(G, "direct test: the exact tails and the Holm correction recomputed here give the same significant terms", all(hs), dsrc)
    need(G, L, f"Each of the {len(dt)} terms is carried by a larger share of the annotated copies in PHRs than in the control duplications, and for {len(dsig)} of them the difference is significant (one-sided Fisher exact test, Holm correction over the {len(dt)} terms", dsrc)
    dn = [k for k, _ in dfam.most_common()]; need(G, L, f"{A.WORD[len(dn)].capitalize()} families ({', '.join(dn[:-1])} and {dn[-1]}) are the largest contributors to these {len(dsig)} terms, the copies of one family are not independent, and we had chosen the {len(dt)} terms for their excess in PHRs", dsrc)
    # ---- letter: major point 10 (numbers quoted from the cited publications) ---------------------------------------------------------------------------------------------------------
    for t in ("subterminal caps of a 32-bp satellite interspersed with hyperexpanded segmental duplications sit at 42 and 80 of 96 chromosome tips", "remain associated after the bouquet stage in 32% of pachytene cells", "reached most terminal knobs within 0.165 million years", "Across 117 vertebrate genomes"):
        A.exempt(L, t, A.EXEMPT[5])
    tex = A.raw(P); i = tex.index("Exchange between non-homologous chromosome ends is not peculiar to humans."); par = tex[i:tex.index("\n\n", i)]
    refs = {k for m in re.finditer(r"\\cite\{([^}]*)\}", par) for k in m.group(1).split(",")}  # all nine keys were absent from paper.tex before commit 093d10f
    bib = {m.group(1) for m in re.finditer(r"^@\w+\{([^,\s]+),", A.raw("submission/bibliography.bib"), re.M)}
    CONS = "consistency of the letter with the paper, not a data check: the count is the number of distinct citation keys in the paragraph of submission/paper.tex"
    fact(G, f"consistency of the letter with the paper (not a data check): each of the {len(refs)} keys cited in the paragraph on exchange in other species of paper.tex is an entry of submission/bibliography.bib", len(refs) > 0 and refs <= bib, "submission/paper.tex + submission/bibliography.bib")
    need(G, L, f"with {A.WORD[len(refs)]} added references", CONS + " that the letter calls added (their absence before commit 093d10f is not checked here)")
    # the same quoted numbers in the Discussion of the paper
    for t in ("sit at 42 and 80 of 96 chromosome tips, respectively", "remain associated after the bouquet stage in 32% of pachytene cells", "reached most terminal knobs within 0.165 million years", "Across 117 vertebrate genomes"): A.exempt(P, t, A.EXEMPT[5])
    A.exempt(P, "subterminal caps of a 32-bp satellite", A.EXEMPT[5])
    # ---- letter: minor point 12 --------------------------------------------------------------------------------------------------------------------------------------------
    need(G, L, f"For {n_arr} arrays in {A.WORD[n_ind]} individuals whose complete arrays Xiao et al. also counted on spanning nanopore reads, the two counts agree within one unit in {n_in1}", XT)
    need(G, L, f"The telomere tracts assembled next to our {n_flank:,} windows reproduce two of the three shortest ends of that study, with 12p and 17p ranking {A.ORD[rk['chr12_p']]} and {A.ORD[rk['chr17_p']]} of {n39} ends without the acrocentric short arms and the sex chromosomes and 20q {A.ORD[rk['chr20_q']]}, but not its longest, with 4q, 12q and 3p ranking {ordinal(min(lo))} to {ordinal(max(lo))}", T + " + " + X + "final_flank_names.tsv.xz")
    need(G, L, f"(Spearman ρ = {r35:.2f} over {n35} ends, {ci35}, and ρ = {r44:.2f} when we include the acrocentric short arms and the sex chromosomes)", T)
    need(G, P, f"The telomere tracts assembled next to our {n_flank:,} windows reproduce two of the three shortest ends of that study, 12p and 17p ranking {A.ORD[rk['chr12_p']]} and {A.ORD[rk['chr17_p']]} of {n39} ends without the acrocentric short arms and the sex chromosomes and 20q {A.ORD[rk['chr20_q']]}, but not its longest, with 4q, 12q and 3p ranking {ordinal(min(lo))} to {ordinal(max(lo))}", T + " + " + X + "final_flank_names.tsv.xz")
    need(G, P, f"(Spearman ρ = {r35:.2f} over {n35} such ends, {ci35}, and ρ = {r44:.2f} when the acrocentric and sex-chromosome ends are included)", T)
    # ---- letter: Referee 5, L152-154 ---------------------------------------------------------------------------------------------------------------------------------------
    need(G, L, f"CHM13 carries {chm['chr4_qarm']} copies on each of 4q and 10q ({dux_chr['chr4']} and {dux_chr['chr10']} inside the PHRs), above both medians", DUX + " + " + xs)
    need(G, L, f"In CHM13, {zga['PHR_a']} of the {zga['PHR_K']} annotated PHR copies carry zygotic genome activation", csrc)
    need(G, L, f"The term stays significant after the global Holm correction down to {thr} copies (fold {zl(thr, 1)}, Holm {float(zl(thr, 2)):.3f}) and fails at {thr - 1} (Holm {float(zl(thr - 1, 2)):.3g})", zs)
    need(G, L, f"All {len(both)} haplotypes with both 4q and 10q assembled carry at least {dmin} DUX4 copies at the two ends together (median {st.median(both):.0f}, maximum {max(both)})", zs)
    need(G, L, f"In CHM13, {dux_chr['chr4'] + dux_chr['chr10']} of the {int(chm['chr4_qarm']) + int(chm['chr10_qarm'])} copies at these two ends lie inside the PHRs", DUX + " + " + xs)
    rows = list(openpyxl.load_workbook(io.BytesIO((A.ROOT / "submission/source_data/Source_Data_ED2.xlsx").read_bytes()), read_only=True)["ED2"].iter_rows(values_only=True))
    srow = [r for r in rows if r[0] == "SEPTIN14_SEPTIN_CYTOKINESIS"]; ends = rows[0][3:]; nrow = sum(v for v in srow[0][3:] if isinstance(v, (int, float)))
    fact(G, "the SEPTIN14 row of ED2 holds the SEPTIN14-term copies, one per end", len(srow) == 1 and nrow == spa and max(v for v in srow[0][3:] if isinstance(v, (int, float))) == 1 and len(ends) == 48, "submission/source_data/Source_Data_ED2.xlsx + " + csrc)
    top3 = [k for k, _ in sorted(((k, v) for k, v in top.items()), key=lambda kv: -kv[1])[:3]]; need(G, P, f"amplified in many copies, such as {top3[0]}, {top3[1]} and {top3[2]}", m9src)
    need(G, L, f"with a fold enrichment that follows the array length ({zl(dmin, 1)} at {dmin} copies, {zl(dmed, 1)} at {dmed}, {zl(len(dux), 1)} for CHM13's {len(dux)} PHR copies)", zs)
