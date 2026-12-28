"""Audit group `pedigree`: the WashU three-generation pedigree (PAN011 grandfather, PAN010 grandmother, PAN027 mother, PAN028 granddaughter).

Covers the paper sections "Direct test for exchange between non-homologous ends", "Pedigree direct-alignment windows", the legend of Extended Data
Fig. 7, and the letter sections "Referee #1 Major point 2" and "Referee #5 L229-230". Every value comes from a table of the final scan
(whole chromosomes, 10:10 mapping filter, own centromere masks, corrected assemblies v1.3.2), the release README, a script or a log.
Sources: data/audit_sources/pedigree/ (MANIFEST.tsv lists origin host, path and md5, scripts/ci/audit_groups/make_pedigree_sources.py derives the rest),
scripts/pedigree/fig5_v131_check/wholecmp/margins/ (final margins), data/fig5_{v132,rel131}_*.class_winners*.tsv.gz (same md5 as the cluster files of the final scan).
The 21-mer and collinearity check and the minimap2 alignment of the 20 kb tract are derived by make_pedigree_sources.py from the v1.3.1 and v1.3.2 assemblies."""
import collections, hashlib, io, lzma, math, re, statistics


def run(A):
    P, L, G, E, W = A.PAPER, A.LETTER, "pedigree", A.EXEMPT, A.WORD
    D, F = "data/audit_sources/pedigree/", "scripts/pedigree/fig5_v131_check/"; M = F + "wholecmp/margins/"
    both = lambda ph, src: [A.need(G, d, ph, src) for d in (P, L)]
    num = lambda s: int(str(s).replace(",", "").replace("_", ""))
    kb = lambda bp: f"{bp / 1000:,.0f}"
    pct = lambda x, d=2: f"{100 * x:.{d}f}"
    def ordn(x, d):  # 2.2906 -> "2.3rd", the way the text writes percentile ranks
        s = f"{x:.{d}f}"; t = int(s.replace(".", "")[-2:]); return s + ("th" if 10 < t < 14 else {1: "st", 2: "nd", 3: "rd"}.get(t % 10, "th"))
    def xl(path, sheet):
        import openpyxl
        b = (A.ROOT / path).read_bytes(); A.log(f"source {path} sheet {sheet} md5 {hashlib.md5(b).hexdigest()}")
        return list(openpyxl.load_workbook(io.BytesIO(b), read_only=True)[sheet].iter_rows(values_only=True))
    H1, H2 = A.lit("1", E[3]), A.lit("2", E[3]); CI = A.lit("95", E[4])  # copy names of the two haplotypes, and the 95% of the confidence intervals
    for d in (P, L):  # version names of the assemblies
        for v in ("version 1.3.1", "version 1.3.2"): A.exempt(d, v, E[1])
        A.exempt(d, "haplotype 1", E[3]); A.exempt(d, "haplotype 2", E[3])
    A.exempt(L, "Response Figure 2", E[0])
    for ph in ("What we did. 1.", "(Data availability). 2.", "mapping filter. 3."): A.exempt(L, ph, E[4])

    # ---- parameters of the scan, from the logs and scripts that ran it
    LOG = D + "v132_scan_log_heads.log"; SIM = F + "fig5_similarity_s.sbatch"; PLOT = "submission/scripts/figures/fig5_ribbon_plotter.py"
    sw, im = A.grab(LOG, r"^sweepga ([\d.]+)$"), A.grab(LOG, r"^impg ([\d.]+)$")
    freq, nmap = A.grab(LOG, r"frequency(\d+)\.piece", int), A.grab(LOG, r"--num-mappings (\d+:\d+)")
    BT = {t: A.grab(LOG, rf"cid={c} raw=\S*batches(\d+)", int) for t, c in (("pat", "PAN027pat_vs_PAN011_joint"), ("mat", "PAN027mat_vs_PAN010_joint"), ("kid", "PAN028mat_vs_PAN027_joint"))}
    A.fact(G, "the PAN011 to PAN027 and PAN027 to PAN028 alignments ran in the same number of groups, the PAN010 to PAN027 alignment in fewer", BT["pat"] == BT["kid"] > BT["mat"], LOG)
    win, maxd = A.grab(SIM, r"--window-size (\d+)", int), A.grab(SIM, r"--max-depth (\d+)", int)
    minbp, minid = A.grab(PLOT, r"run\.bp >= ([\d_]+) and run\.mean_inter_identity", num), A.grab(PLOT, r"run\.mean_inter_identity >= ([\d.]+) and run\.donor", float)
    hif, pb, mer = A.grab(F + "build_hifiasm.sh", r"--branch ([\d.]+)"), A.grab(F + "pb_dv.sh", r"parabricks_([\d.]+)-1\.sif"), A.grab(F + "short_meryl.sbatch", r"meryl count k=(\d+)", int)
    mq, dup = A.grab(F + "edit_mapq.sh", r"bases_q20 \(MAPQ >= (\d+)\)", int), A.grab(F + "edit_longdv.py", r"int\(q20\) < ([\d.]+) \* int\(a\)", float)
    src = f"{LOG}, {SIM}, {PLOT}, {F}pb_dv.sh, {F}build_hifiasm.sh, {F}edit_mapq.sh, {F}edit_longdv.py"
    whole = A.grab(LOG, r"piece(\d+)\.batches", int); fai_ = [int(l.split("\t")[1]) for l in A.raw("data/fig5_v132_PAN027pat_vs_PAN011_joint.query.fa.fai").splitlines()]
    A.fact(G, "the piece size of the alignment is longer than every query chromosome, so the queries are whole chromosomes", whole > max(fai_), LOG)
    for ph in (f"We aligned whole chromosomes, in {W[BT['pat']]} groups ({W[BT['mat']]} for the transmission from PAN010 (grandmother)), with sweepga {sw}",
               f"frequency threshold {freq}, many-to-many mappings", f"We filtered to {nmap} mapping classes, ranked by identity, and summarized the query in non-overlapping {win // 1000} kb windows",
               f"inter-chromosomal alignment depth above {maxd}", f"we computed impg {im}", f"We kept runs of at least {minbp // 1000} kb with mean identity at least {minid}", f"hifiasm {hif}, Flye", f"Parabricks {pb} DeepVariant"):
        A.need(G, P, ph, src)
    for ph in (f"We aligned whole chromosomes, filtered the alignments to {nmap} mappings, as in the submission, and classified {win // 1000} kb windows", f"We kept runs of at least {minbp // 1000} kb at identity at least {minid}"): A.need(G, L, ph, src)
    both(f"Where fewer than {100 * dup:.0f}% of the short-read bases at a site had mapping quality {mq} or more", src)
    A.need(G, P, f"assembly {mer}-mers absent from the individual's Illumina reads", F + "short_meryl.sbatch")
    A.need(G, P, f"Merqury error k-mers (assembly {mer}-mers absent from the person's Illumina reads)", F + "short_meryl.sbatch"); A.need(G, L, f"(assembly {mer}-mers absent from the person's Illumina reads) on both sides of the PAR1 runs", F + "short_meryl.sbatch")

    # ---- the release v1.3.2 (correction of the four assemblies)
    RD = D + "release_README.md"; ch = A.tsv(D + "release_changes.summary.tsv"); qv = A.tsv(D + "release_qv.tsv")
    app = lambda *s: sum(num(r["changes"]) for r in ch if r["status"] == "applied" and (not s or r["source"] in s))
    total, rel = app(), app("het_phased", "round4"); kept, back = A.grab(RD, r"\((\d+) sites, changes of the cell line\)", int), A.grab(RD, r"put the released sequence back at (\d+) differences", int)
    A.fact(G, "applied changes of the release table equal the total of the release README", total == A.grab(RD, r"\| all \| \| [\d,]+ \| [\d,]+ \| [\d,]+ \| [\d,]+ \| ([\d,]+) \|", num), RD)
    A.fact(G, "changes decided with relatives (het_phased + round4) and sites left unchanged (kept + put back) equal the README sentence", (rel, kept + back) == (A.grab(RD, r"decide ([\d,]+) changes", num), A.grab(RD, r"and to leave (\d+) further sites unchanged", int)), RD)
    rng = A.grab(RD, r"all (\d+-\d+) bp repeat lengths")
    rs = D + "release_changes.summary.tsv, " + RD
    A.need(G, P, f"In total we made {total:,} changes", rs); A.need(G, L, f"We made {total:,} changes (release v1.3.2", rs)
    both(f"We used data of relatives to decide {rel:,} of them, all {rng} bp repeat lengths, and to leave {kept + back} further sites unchanged", rs)
    hap = [r for r in qv if r["haplotype"] != "both"]; v1, v2 = [[r for r in hap if r["version"] == v] for v in ("v1.3.1", "v1.3.2")]; qs = lambda rows: (f"{min(float(r['QV']) for r in rows):.2f}", f"{max(float(r['QV']) for r in rows):.2f}")
    up = sum(float(a["QV"]) < float(b["QV"]) for a in v1 for b in v2 if (a["sample"], a["haplotype"]) == (b["sample"], b["haplotype"]))
    A.fact(G, "the quality value rose in every haplotype", up == len(v1) == len(v2), D + "release_qv.tsv")
    ind = sorted({r["sample"] for r in qv}); A.fact(G, "the quality table holds the four individuals of the family, one of them the focal individual PAN027 and each in both versions", len(ind) == len({r["sample"] for r in v1}) == len({r["sample"] for r in v2}) and "PAN027" in ind, D + "release_qv.tsv")
    A.need(G, P, f"we corrected the version {v1[0]['version'][1:]} assemblies of the {W[len(ind)]} individuals with each individual's own reads, which gave version {v2[0]['version'][1:]}", D + "release_qv.tsv")
    A.need(G, P, f"On the assemblies of all {W[len(ind)]} individuals corrected with their own reads (Methods)", D + "release_qv.tsv")
    A.need(G, P, f"after we corrected the assemblies of all {W[len(ind)]} individuals (Methods)", D + "release_qv.tsv")
    for ph_ in ("We joined two neighbouring windows into one run only when", "separate the two copies of every chromosome", "identity to that parent's two haplotypes before comparison", "with the two haplotypes of PAN011 (upper, lower)"): A.exempt(P, ph_, E[4])  # a diploid individual has two haplotypes, a join takes two windows
    both(f"The Merqury quality value rose in all {W[up]} haplotypes", D + "release_qv.tsv"); both(f"({qs(v1)[0]}-{qs(v1)[1]} in v1.3.1, {qs(v2)[0]}-{qs(v2)[1]} in v1.3.2)", D + "release_qv.tsv")
    both(f"the error k-mers fell from {sum(int(r['error_kmers']) for r in v1):,} to {sum(int(r['error_kmers']) for r in v2):,}", D + "release_qv.tsv")
    old, tail = A.grab(RD, r"the last ([\d,]+) bp of PAN011 haplotype 2 chr9q", num), A.grab(RD, r"a ([\d,]+) bp tail without telomeric repeats", num)

    # ---- the chr9q terminus of PAN011 (grandfather): 21-mers, collinearity, dice, alignment
    DK = D + "derived_9q_checks.tsv"; dk = {r["check"]: int(r["value"]) for r in A.tsv(DK)}
    blk, last = dk["kmer_block_bp"], A.grab(DK, r"against the last (\d+) Mb of PAN011", int); col = max(int(c.split("_")[-1]) for c, v in dk.items() if c.startswith("collinear_probe_") and v == 1)
    A.fact(G, "every probe position of the reverse-complement copy lies on one anti-diagonal", all(v == 1 for c, v in dk.items() if c.startswith("collinear_probe_")), DK)
    both(f"{kb(old)} kb of the chr9q haplotype {H2} of PAN011 (grandfather), which contained a {kb(blk)} kb copy", f"{RD}, {DK}")
    both(f"we removed a {kb(tail)} kb tail without telomeric repeats", RD)
    both(f"the terminal {kb(blk)} kb of", DK)
    dc = {r["candidate"]: r for r in A.tsv(D + "fig5d_candidate_graph_dice_9q.tsv")}; dsrc = D + "fig5d_candidate_graph_dice_9q.tsv"
    dco, dor, dch3 = float(dc["DAD_chr9h2_CORR"]["tract_dice"]), float(dc["DAD_chr9h2_ORIG"]["tract_dice"]), float(dc["DAD_chr3h2"]["tract_dice"])
    A.fact(G, "chr3q is second after the corrected chr9q homolog among the candidates with a dice value, and chr9q haplotype 1 has none", dch3 == max(float(r["tract_dice"]) for k, r in dc.items() if r["tract_dice"] != "NA" and k != "DAD_chr9h2_CORR") and dc["DAD_chr9h1"]["tract_dice"] == "NA", dsrc)
    A.need(G, P, f"Methods) {dco:.4f} across the", dsrc)
    six_ = [k for k in dc if k != "DAD_chr9h2_ORIG"]; A.need(G, P, f"the paternal chr9q of PAN027 (mother) and of {W[len(six_)]} ends of PAN011 (grandfather) from the corrected assemblies", dsrc); A.need(G, L, f"We offered {W[len(six_)]} ends of the grandfather and the released chr9q at once", dsrc)
    AE = D + "fig5d_candidate_graph_dice_9q.all_ends.tsv"; ae = {r["candidate"]: r["tract_dice"] for r in A.tsv(AE)}; rk_ = sorted(((float(v), k) for k, v in ae.items() if v != "NA" and k != "DAD_chr9h2_ORIG"), reverse=True)
    A.fact(G, "the comparison with one end at a time covers both ends of the 46 chromosomes of PAN011 and the released chr9q, and chr9q and the two copies of chr3q come first", len(ae) - 1 == 92 and "DAD_chr9h2_ORIG" in ae and [k for _, k in rk_[:3]] == ["DAD_chr9h2_CORR", "DAD_chr3h2", "DAD_chr3h1_q"], AE)
    for d_, s_ in ((P, f"Of all {len(ae) - 1} chromosome ends of PAN011, each aligned separately to the paternal chr9q of PAN027, this chr9q"), (L, f"We also aligned the paternal chr9q with each of his {len(ae) - 1} chromosome ends separately: the corrected chr9q haplotype {H2}")): A.need(G, d_, f"{s_} ({rk_[0][0]:.4f}) and his two copies of chr3q ({rk_[1][0]:.4f} and {rk_[2][0]:.4f}) rank first, {len(rk_) - 3} others reach at most {rk_[3][0]:.4f}, and {sum(v == 'NA' for v in ae.values())} do not align over the tract.", AE)
    A.need(G, P, f"We also aligned the paternal chr9q with each of the {len(ae) - 1} chromosome ends of PAN011 ({(len(ae) - 1) // 2} chromosomes, both ends) in separate runs", AE); A.need(G, P, f"and with {W[len(six_)]} of his chromosome ends compared together", dsrc)
    A.fact(G, "every canonical k-mer of the segment falls within chr1p", dk["kmer_in_chr1p"] == dk["kmer_total"], DK)
    A.need(G, P, f"(all {dk['kmer_total']:,} canonical {dk['kmer_k']}-mers of the last {dk['kmer_block_bp'] / 1000:.0f} kb fall within chr1p, and {dk['kmer_anti_diagonal_kmers']:,} of them lie on one anti-diagonal", DK)
    NS = D + "pedigree_runs_N.tsv"; RS = D + "runs_read_span.tsv"; VC = D + "pedigree_runs_vcf.tsv"; pq = {r[k] for r in A.tsv(D + "own_pedigree_runs.runs.tsv") if r["category"] == "PAR_XY" for k in ("query", "donor")}
    ns = [r for r in A.tsv(NS) if r["region"] in pq]; rsp = [r for r in A.tsv(RS) if r["region_v132"] in pq]; vc = [r for r in A.tsv(VC) if (r["run_id"], r["role"]) in {(x["run_id"], x["role"]) for x in rsp}]; iv = {}
    for r in rsp: iv.setdefault(r["region_v132"], []).append(r)
    A.fact(G, "the N, read-span and VCF tables hold the four intervals of the two PAR1 runs", {r["region"] for r in ns} == set(iv) == pq and len(vc) == len(pq), f"{NS}, {RS}, {VC}")
    A.fact(G, "no PAR1 interval holds an N or another non-ACGT base, none has an N within 50 kb, and every interval was read in full", all(int(r[k]) == 0 for r in ns for k in ("N_in", "nonACGTN_in", "N_in_pm50kb")) and all(int(r["len_read"]) == int(r["region"].rsplit("-", 1)[1]) - int(r["region"].rsplit(":", 1)[1].split("-")[0]) for r in ns), NS)
    A.fact(G, "no PAR1 interval differs between v1.3.1 and v1.3.2", all(int(r["bp_changed_v131_v132"]) == 0 for r in rsp) and all(int(r["vcf_records"]) == 0 for r in vc), f"{RS}, {VC}")
    bst = lambda v, k, t="": max([int(r[k]) for r in v if r["dataset"].startswith(t)] or [0]); mg = int(re.search(r"interval plus (\d) kb", (A.ROOT / "scripts/pedigree/fig5_v131_check/runspan/runs_read_span.py").read_text())[1])
    mq = int(re.search(r"also at MAPQ >= (\d+)", (A.ROOT / "scripts/pedigree/fig5_v131_check/runspan/runs_read_span.py").read_text())[1]); VER = A.EXEMPT[1]
    A.need(G, P, f"counted on the winnowmap {A.lit('2.03', VER)} alignments of each person's reads to version {A.lit('1.3.1', VER)} after lifting the intervals with the release chain", "scripts/pedigree/fig5_v131_check/runspan/runs_read_span.py")
    A.exempt(L, "no interval differs between versions 1.3.1 and 1.3.2", VER)
    ont = [bst(v, "span5k_q20", "ont") for v in iv.values()]; nN = int(re.search(r'a-(\d+),b\+', (A.ROOT / 'scripts/ci/pedigree_runs_N.py').read_text())[1]) // 1000
    A.need(G, P, f"None of their {W[len(iv)]} intervals (transmitted and donor side) contains an N, and each is spanned end to end, with {mg} kb on each side, by at least {min(ont)} single ONT reads of its carrier at mapping quality {mq} or more", f"{RS}, {NS}")
    A.need(G, L, f"The {W[len(iv) // 2]} PAR1 runs, on the transmitted and on the donor side, lie in sequence without any N within {nN} kb. Each of these {W[len(iv)]} intervals is spanned end to end, with {mg} kb on each side, by at least {min(ont)} single ONT reads of the person who carries it at mapping quality {mq} or more", f"{RS}, {NS}")
    A.need(G, L, f"with all {dk['kmer_total']:,} canonical {dk['kmer_k']}-mers of the last {dk['kmer_block_bp'] / 1000:.0f} kb within chr1p and {dk['kmer_anti_diagonal_kmers']:,} of them on one anti-diagonal", DK)
    TF, TP = D + "tract_9q_flanks.tsv.xz", D + "tract_9q_pedigree.tsv"; tf = A.tsv(TF); tp = {r["target"].split(":")[0]: r for r in A.tsv(TP) if r["aligner"] == "asm5"}
    st = lambda r: "whole" if int(r["tract_bp_covered"]) >= 0.9 * 20000 else "none" if int(r["tract_bp_covered"]) < 0.1 * 20000 else "part"; ks = lambda r: "whole" if float(r["windows_present"]) >= 0.9 else "none" if float(r["windows_present"]) < 0.1 else "part"
    A.fact(G, "alignment and exact 31-mers put every chr9q and chr3q end in the same class (whole tract, part, none), and an end without the tract holds N only farther from the telomere than the tract lies in any end of the same arm", all(st(r) == ks(r) for r in tf) and all(int(r["nearest_N_to_telomere_bp"]) > max(int(x["tract_far_edge_to_telomere_bp"]) for x in tf if x["target"][-9:] == r["target"][-9:] and st(x) == "whole") for r in tf if int(r["N"]) and st(r) != "whole"), TF)
    q9, q3 = ([r for r in tf if r["target"].endswith(f"_{c}_qarm")] for c in ("chr9", "chr3")); nw = lambda v: sum(st(r) == "whole" for r in v); byi = collections.defaultdict(list)
    for r in q9: byi[r["target"].split("#")[0]].append(st(r))
    with lzma.open(A.ROOT / "data/audit_sources/homogenization/keep18794.txt.xz", "rt") as fh: keep = [l.split()[0] for l in fh]
    nas = len({"#".join(k.split("#")[:2]) for k in keep}); A.fact(G, "the table holds every chr9q and chr3q end of the final set", {r["target"] for r in tf} == {k for k in keep if k.endswith(("_chr9_qarm", "_chr3_qarm"))}, TF)
    two = [sorted(v) for v in byi.values() if len(v) == 2]; ds = sorted(float(tp[f"PAN011#{h}#chr3"]["d_sub"]) for h in "12")
    A.fact(G, "the tract is identical in PAN011#2 chr9q over its whole length and has no asm5 record in PAN011#1 chr9q", tp["PAN011#2#chr9"]["mismatches"] == "0" and tp["PAN011#2#chr9"]["tract_bp_covered"] == "20000" and tp["PAN011#1#chr9"]["records"] == "0", TP)
    A.need(G, L, f"The two chr3q copies of PAN011 differ from the tract at {100 * ds[0]:.2f}% and {100 * ds[1]:.3f}% of aligned bases, and his corrected chr9q haplotype {H2} at none", TP)
    TA = D + "tract_9q_all_arms.tsv.xz"; ta = A.tsv(TA); A.fact(G, "the table of all arms holds every end of the final set and gives the coverage of the chr9q and chr3q table", {r["target"] for r in ta} == set(keep) and {r["target"]: r["tract_bp_covered"] for r in tf}.items() <= {r["target"]: r["tract_bp_covered"] for r in ta}.items(), TA)
    na, wa = (collections.Counter(re.search(r"_(chr\w+_[pq])arm$", r["target"])[1] for r in ta if c(r)) for c in (lambda r: True, lambda r: st(r) == "whole")); top = [a for a, _ in wa.most_common() if a not in ("chr3_q", "chr9_q") and 2 * wa[a] > na[a]]
    A.fact(G, "the arms other than chr3q on which more than half of the ends hold the whole tract are chr19p, chr15q and chr11p", len(top) == 3, TA); oth = " and ".join(", ".join(f"{wa[a]} of {na[a]} {a.replace('_', '')}" for a in x) for x in (top[:-1], top[-1:])) + " ends"
    A.need(G, L, f"The whole tract is present in {nw(q9)} of {len(q9)} chr9q ends and in {nw(q3)} of {len(q3)} chr3q ends of the {nas} assemblies, and also in {oth}", TF + " + " + TA)
    A.need(G, L, f"Of the {len(two)} individuals with both chr9q ends, {two.count(['none', 'whole'])} have one copy with the whole tract and one without it, as PAN011 has", TF)
    A.need(G, L, f"matches the chr9q of PAN027 at {dch3:.4f}, while his other chr9q haplotype does not carry the sequence", dsrc)
    itm = A.tsv(M + "margins_items.tsv"); cand = lambda st, k: next(r for r in itm if r["state"] == st and r["kind"] == "candidate" and r["item"] == k)
    tr = lambda r: tuple(int(x) for x in re.search(r":(\d+)-(\d+)$", r["interval"]).groups()); t0, t1 = tr(cand("v132", "chr9q_tract")); tkb = (t1 - t0) // 1000
    tw = int(dc["DAD_chr9h2_CORR"]["tract_windows"]); A.fact(G, "the tract spans as many windows as the graph dice table counts", len([s for s in range(0, t1, win) if t0 <= s < t1]) == tw, dsrc)
    msrc = f"{DK} (minimap2 -c of the tract against the last {last} Mb of PAN011 chr9 haplotype 1, presets asm5 and asm20)"; A.fact(G, "minimap2 asm5 gives no alignment of the tract and asm20 gives one", dk["asm5_alignments"] == 0 and dk["asm20_alignments"] == 1, msrc)
    A.need(G, L, f"(minimap2 gives no alignment of the {tkb} kb tract in the last {last} Mb of this haplotype with the asm5 preset, and one of {dk['asm20_aligned_bp']} bp, {dk['asm20_matching_bp']} matching bases, with asm20)", msrc)
    A.need(G, L, f"We scored each candidate with the graph dice similarity of IMPG (implicit pangenome graph) over the {tkb} kb tract", dsrc)
    A.need(G, L, f"| {dco:.4f} |", dsrc); A.need(G, L, f"| chr3q haplotype {H2} of PAN011 | {dch3:.4f} |", dsrc); A.need(G, L, f"| released (misassembled) chr9q haplotype {H2} of PAN011 | {dor:.4f} |", dsrc)
    # competitive test parameters
    CMP = F + "fig5d_competition.sbatch"; Ecl, ff, st = A.grab(CMP, r"^E=(\d+)", int), A.grab(CMP, r"--fastga-frequency (\d+)", int), A.grab(CMP, r"a \+= (\d+)", int)
    fai = [int(l.split("\t")[1]) for l in A.raw(D + "fig5d_candidates.fa.fai").splitlines()]; A.fact(G, "every candidate end is as long as the terminal piece", set(fai) == {Ecl}, D + "fig5d_candidates.fa.fai")
    A.need(G, P, f"We took the terminal {kb(Ecl)} kb of the paternal chr9q of PAN027 (mother)", CMP); A.need(G, P, f"FastGA frequency {ff} so that no candidate is filtered out", CMP); A.need(G, P, f"and scored them with impg {im}", CMP); A.need(G, P, f"similarity in {st // 1000} kb windows of the PAN027 chr9q in graph mode", CMP)
    A.exempt(P, "haplotypes 1 and 2", E[3])
    A.need(G, P, f"averaged over the {W[tw]} windows of the tract", dsrc)
    t = lambda st_: cand(st_, "chr9q_tract")["interval"].split(":")[1].split("-"); a, b, c, d = (int(x) for x in t("v132") + t("v11"))
    A.need(G, P, f"PAN027\\#{H2}\\#chr9:{a:,}-{b:,})", M + "margins_items.tsv")
    A.need(G, P, f"is the chr3q of PAN011 over a {(b - a) // 1000} kb tract", M + "margins_items.tsv")
    A.need(G, P, f"across the {(b - a) // 1000} kb tract, against {dor:.4f} for the released haplotype, and his chr3q is second at {dch3:.4f}", dsrc)

    # ---- the runs of the scan, their comparison with the inherited copy, and the second scan without a mapping filter
    RT = D + "own_pedigree_runs.runs.tsv"; FT = "submission/supporting_material/Fig5_pedigree_runs.tsv"; CK = D + "runs_direct_check.tsv"; CC = D + "runs_direct_check.controls.tsv"; DR = D + "direct_scan.runs.tsv"; DI = D + "direct_scan.implants.tsv"
    runs = A.tsv(RT); ft = A.tsv(FT); ck = A.tsv(CK); n = len(runs); kb_ = lambda rs_: kb(sum(num(r["bp"]) for r in rs_)); TN = {"pat": "PAN011_to_PAN027", "mat": "PAN010_to_PAN027", "kid": "PAN027_to_PAN028"}
    A.fact(G, "the published run table holds the runs of the scan with the comparison of runs_direct_check.py", [(TN[r["transmission"]], r["run_id"], r["query"], r["donor"], r["bp"]) for r in runs] == [(r["transmission"], r["run_id"], r["query"], r["donor"], r["bp"]) for r in ft] and sorted((TN[r["transmission"]], r["query_chrom"], r["query_start"], r["query_end"], r["verdict"], r["own_differences"]) for r in ck) == sorted((r["transmission"], *re.search(r"(chr\w+):(\d+)-(\d+)$", r["query"]).groups(), r["verdict"], r["own_differences"]) for r in ft), f"{FT}, {RT}, {CK}")
    A.fact(G, "the three transmissions are PAN011 to PAN027 (pat), PAN010 to PAN027 (mat) and PAN027 to PAN028 (kid)", {(r["transmission"], r["query"][:6], r["donor"][:6]) for r in runs} == {("pat", "PAN027", "PAN011"), ("mat", "PAN027", "PAN010"), ("kid", "PAN028", "PAN027")}, RT)
    par = [r for r in ft if r["category"] == "PAR_XY"]; out = [r for r in ft if r["category"] != "PAR_XY"]; aa = [r for r in out if r["category"] == "acro_acro"]; ex = [r for r in out if r["whole_run_exact"] == "1"]; near = [r for r in out if r["verdict"] == "inherited" and r["whole_run_exact"] == "0"]; oth = [r for r in out if r["verdict"] == "other"]
    trk = lambda t, c: [r for r in ft if r["transmission"] == TN[t] and r["category"] == c]; inh = lambda rs_: all(r["verdict"] == "inherited" for r in rs_)
    A.fact(G, "the PAR1 runs are in the transmission PAN011 to PAN027 and join Xp to Yp", {(r["transmission"], r["query_arm"], r["donor_arm"]) for r in par} == {(TN["pat"], "chrX_p", "chrY_p")}, FT)
    A.fact(G, "the runs identical over their whole length have no difference to the own chromosome, the others that are inherited have one or two, and every run is in one class", all(int(r["own_differences"]) == 0 for r in ex) and {int(r["own_differences"]) for r in near} == {1, 2} and len(ex) + len(near) + len(oth) == len(out), FT)
    dd = [int(r["donor_differences"]) for r in near]; sr = f"{FT}, {CK}"
    A.need(G, P, f"The scan calls {n} runs ({kb_(ft)} kb): {W[len(par)]} in PAR1, {len(aa)} between acrocentric short arms and {W[len(out) - len(aa)]} others", sr)
    A.need(G, P, f"Of the {len(out)} runs outside PAR1, {len(ex)} are identical to the parent's own chromosome over their whole length, and {len(near)} differ from it at one or two bases and from the other chromosome at {min(dd)} to {max(dd)}", sr)
    A.need(G, L, f"The first scan calls {n} runs, {len(out)} of them outside PAR1. Of these, {len(ex)} are identical to the parent's own chromosome over their whole length, and {len(near)} differ from it at one or two bases and from the other chromosome at {min(dd)} to {max(dd)}", sr)
    o_ = {r["query_arm"]: r for r in oth}; LR = D + "last_runs.tsv"; lr = A.tsv(LR); own_ = {r["chrom"]: r for r in lr if r["compared_with"] == "own"}; c21 = D + "direct_scan.chr21_windows.tsv"; RG = D + "rdna_gaps.tsv"; b_ = lambda c: kb(int(o_[c]["bp"])); d13, d22 = own_["chr13"], own_["chr22"]
    A.fact(G, "the last three runs are on chr13, chr22 and chr21, and the table of their differences holds them", set(o_) == {"chr13_p", "chr22_p", "chr21_p"} and sorted({(r["run_id"], r["start"], r["end"]) for r in lr}) == sorted((r["run_id"], *re.search(r":(\d+)-(\d+)$", r["query"]).groups()) for r in oth), f"{FT}, {LR}")
    wd13 = int(d13["last_place"]) - int(d13["first_place"]); A.fact(G, "the chr22 run differs from the inherited copy by one deletion only, the chr13 run by one deletion and two substitutions", (d22["places"], d22["mismatched"], d22["inserted"]) == ("1", "0", "0") and d22["differences"] == d22["deleted"] and (d13["places"], d13["mismatched"], d13["inserted"]) == ("3", "2", "0"), LR)
    r21 = o_["chr21_p"]; A.fact(G, "the chr21 run is from PAN011 to PAN027 and its other chromosome is chr14", r21["transmission"] == TN["pat"] and r21["donor_arm"] == "chr14_p", FT)
    w21 = A.tsv(c21); ok21 = [r["other_differences"] != "NA" and int(r["other_differences"]) <= 1 and (r["same_differences"] == "NA" or int(r["same_differences"]) >= 3) for r in w21]; lg = max(len(x) for x in "".join("1" if v else "0" for v in ok21).split("0")) * win // 1000
    st21 = "".join("1" if v else "0" for v in ok21).index("1" * (lg * 1000 // win)); q21 = [int(x) for x in r21["query"].split(":")[1].split("-")]; A.fact(G, "the longest stretch that supports an exchange in the second scan overlaps the chr21 run", int(w21[st21]["start"]) < q21[1] and int(w21[st21]["start"]) + lg * 1000 > q21[0], c21)
    g21 = [r for r in A.tsv(RG) if (r["sample"], r["chrom"]) == ("PAN011", "chr21")]; A.fact(G, "the rDNA arrays of both copies of the chr21 of PAN011 contain a gap", len(g21) == 2 and all(int(r["gaps"]) > 0 for r in g21), RG)
    AN = D + "PAN027_chr21_paternal_rdna.tsv"; A.fact(G, "the chr21 run lies inside the rDNA array of PAN027", any(r["annotation"] == "rDNA" and int(r["start"]) <= q21[0] and q21[1] <= int(r["end"]) for r in A.tsv(AN)), AN)
    A.need(G, P, f"Of the last {W[len(oth)]}, one on chr13 ({b_('chr13_p')} kb) and one on chr22 ({b_('chr22_p')} kb) differ from the inherited copy at one place each, where {d13['deleted']} and {d22['deleted']} bp are missing in the child (the first with {W[int(d13['mismatched'])]} substitutions within {wd13} bp). The third, on chr21 ({b_('chr21_p')} kb), lies in the rDNA array and is closer to the chr14 of PAN011 ({r21['donor_differences']} differences against {r21['own_differences']})", f"{LR}, {FT}")
    A.need(G, P, f"The second scan supports an exchange there over {lg} kb, below its minimum of {A.grab(F + 'wholecmp/direct_tables.py', r'W, MINW = 2000, (\d+)', int) * win // 1000} kb", c21); A.need(G, P, f"An {b_('chr21_p')} kb stretch of the chr21 ribosomal DNA (rDNA) array from PAN011 to PAN027 stays undecided", FT)
    A.need(G, L, f"Of the last {W[len(oth)]}, {W[2]} differ from the inherited copy at one place each, where {d13['deleted']} and {d22['deleted']} bp are missing in the child", LR); A.need(G, L, f"The third ({b_('chr21_p')} kb, from PAN011 (grandfather) to PAN027 (mother)) lies in the ribosomal DNA array of chr21 and is closer to his chr14 ({r21['donor_differences']} differences against {r21['own_differences']})", FT)
    dr = A.tsv(DR); SCN, PRF, TAB, IMP = (F + "wholecmp/" + x for x in ("direct_scan.py", "direct_profile.py", "direct_tables.py", "implant.py"))
    A.fact(G, "the second scan finds only two runs, chrX on chrY in PAN011 to PAN027, each inside one PAR1 run, and the column direct_scan marks the PAR1 runs only", len(dr) == 2 and all((r["transmission"], r["chrom"], r["donor_windows"].split(":")[0]) == ("pat", "chrX", "chrY") for r in dr) and all(any(int(x["query"].split(":")[1].split("-")[0]) <= int(r["start"]) and int(r["end"]) <= int(x["query"].split("-")[-1]) for x in par) for r in dr) and {r["query"] for r in ft if r["direct_scan"] == "1"} == {r["query"] for r in par}, f"{DR}, {FT}")
    dl_ = [kb(int(r["end"]) - int(r["start"])) for r in dr]; mw = A.grab(TAB, r"W, MINW = 2000, (\d+)", int); mx, mn = A.grab(TAB, r"int\(o\) <= (\d+) and", int), A.grab(TAB, r"int\(s\) >= (\d+)\)", int); nal = A.grab(PRF, r'"-N","(\d+)"', int); far = A.grab(IMP, r"Implants stay >= (\d+) kb apart", int); mm2 = A.grab(F + "wholecmp/runs_direct_check.sbatch", r"minimap2-([\d.]+)/bin")
    A.fact(G, "the rule of the second scan is one difference at most to the other chromosome and three at least to the own one", (mx, mn) == (1, 3) and A.grab(SCN, r"d is None or d>=(\d+)", int) == mn, f"{TAB}, {SCN}")
    A.need(G, P, f"aligned it with minimap2 {mm2} (preset asm5) to both copies of its own and of the other chromosome", F + "wholecmp/runs_direct_check.sbatch")
    A.fact(G, "the scan ranks the mappings of the filter by identity (sweepga --scoring ani)", set(re.findall(r"--scoring ([a-z-]+)", A.raw(D + "v132_scan_log_heads.log"))) == {"ani"}, D + "v132_scan_log_heads.log"); mind = A.grab(PRF, r'\["same_differences"\]\)>=(\d+)', int); pcs = A.grab(PRF, r"range\(s,e,(\d+)\)", int) // 1000
    A.need(G, P, f"to both haplotypes of the parent with minimap2 {mm2} (preset asm5) and took every stretch of at least {mw * win // 1000} kb whose {win // 1000} kb windows", SCN); A.need(G, P, f"kept those with {W[mind]} or more differences from the own chromosome, cut them into {pcs} kb pieces and aligned the pieces to the whole parent with up to {nal} alignments each", PRF)
    A.need(G, P, f"at least {W[mw]} consecutive windows differ from another chromosome at one base at most, and from both copies of the own chromosome at {W[mn]} or more", TAB); A.need(G, P, f"differ from the own chromosome at {W[mn]} or more bases or do not align to it completely", SCN)
    A.need(G, P, f"This scan finds only PAR1 ({dl_[0]} and {dl_[1]} kb of its {W[len(par)]} runs)", DR)
    im_ = [r for r in A.tsv(DI)]; il = {}
    for r in im_: il.setdefault(int(r["length"]) // 1000, []).append(r)
    A.fact(G, "no run of the implant test lies outside the implants, and every length has the same number of implants in each transmission", not any(r["donor"] == "none" for r in im_) and len({c for v in il.values() for c in collections.Counter(r["transmission"] for r in v).values()}) == 1, DI)
    fd = {k_: (sum(int(r["found"]) for r in v), len(v)) for k_, v in il.items()}; pc0 = lambda k_: f"{100 * fd[k_][0] / fd[k_][1]:.0f}"; k1, k2, k3 = sorted(fd)
    A.need(G, P, f"put each in place of the matching stretch (aligned over at least {round(100 * A.grab(IMP, r'>=(0\.\d+)\*L', float))}% of its length) of another acrocentric short arm of the child, at least {far} kb from assembly gaps, and repeated the scan on the {W[len(A.grab(IMP, r'AC=\[([^]]+)\]').split(','))]} acrocentric chromosomes. It finds {fd[k1][0]} of {fd[k1][1]} stretches of {k1} kb ({pc0(k1)}%), {fd[k2][0]} of {fd[k2][1]} of {k2} kb ({pc0(k2)}%) and {fd[k3][0]} of {fd[k3][1]} of {k3} kb ({pc0(k3)}%), and no run elsewhere on these chromosomes", f"{DI}, {IMP}")
    DE = D + "direct_scan.implants_ends.tsv"; ie = {}; [ie.setdefault(int(r["length"]) // 1000, []).append(r) for r in A.tsv(DE)]; fe = {k_: (sum(int(r["found"]) for r in v if r["donor"] != "none"), len(v)) for k_, v in ie.items()}; pe = lambda k_: f"{100 * fe[k_][0] / fe[k_][1]:.0f}"
    A.fact(G, "no run of the implant test between the ordinary ends lies outside the implants, no implant lies on an acrocentric short arm and no donor on the same chromosome", not any(r["donor"] == "none" for v in ie.values() for r in v) and not any(r["chrom"] in ("chr13", "chr14", "chr15", "chr21", "chr22") and int(r["start"]) < 30_000_000 for v in ie.values() for r in v) and not any(r["donor"].endswith("_" + r["chrom"]) for v in ie.values() for r in v), DE)
    na = A.grab(IMP, r"range[(]1,(\d+)[)]", int) - 1; A.need(G, P, f"The same test between the last {A.grab(IMP, r"n-(\d+)000,n") } kb of the other autosomal arms ({len({(r["chrom"], int(r["start"]) < 500_000) for v in ie.values() for r in v})} of these {2 * na - len(A.grab(IMP, r'AC=\[([^]]+)\]').split(","))} arms received a stretch) finds {fe[k1][0]} of {fe[k1][1]} stretches of {k1} kb ({pe(k1)}%), {fe[k2][0]} of {fe[k2][1]} of {k2} kb ({pe(k2)}%) and {fe[k3][0]} of {fe[k3][1]} of {k3} kb ({pe(k3)}%), and no run elsewhere on the {na} autosomes", f"{DE}, {IMP}")
    # the first scan: windows shifted, and the same planted stretches
    SR, FI, FR, SW = D + "first_scan.shifted_runs.tsv", D + "first_scan.implants.tsv", D + "first_scan.implant_runs.tsv", F + "wholecmp/shift_windows.sbatch"; sr_ = A.tsv(SR); shf = sorted({int(r["shift_bp"]) for r in sr_}); hits = lambda c, a_, b_, o, rs_: any(x[0] == c and x[3] == o and x[1] < b_ and x[2] > a_ for x in rs_)
    pr_ = {t: [(m_[1], int(m_[2]), int(m_[3]), re.search(r"(chr\w+):", r["donor"])[1]) for r in runs if r["transmission"] == t for m_ in [re.search(r"(chr\w+):(\d+)-(\d+)$", r["query"])]] for t in TN}; sh_ = {(t, s_): [(r["query_chrom"], int(r["query_start"]), int(r["query_end"]), r["donor_chrom"]) for r in sr_ if r["transmission"] == t and int(r["shift_bp"]) == s_] for t in TN for s_ in shf}
    ns_ = [sum(len(sh_[t, s_]) for t in TN) for s_ in shf]; ag_ = [sum(hits(*x[:3], x[3], sh_[t, s_]) for t in TN for x in pr_[t]) for s_ in shf]; ks = [f"{s_ / 1000:g}" for s_ in shf]
    A.need(G, P, f"The list of runs depends on where the {win // 1000} kb windows start. With the windows shifted by {ks[0]}, {ks[1]} and {ks[2]} kb the scan calls {ns_[0]}, {ns_[1]} and {ns_[2]} runs, and {ag_[0]}, {ag_[1]} and {ag_[2]} of the {n} runs overlap one of them with the same donor chromosome", SR)
    ob = [r for r in sr_ if r["verdict"] == "other"]; pl = {(r["transmission"], r["query_chrom"], r["donor_chrom"]): (int(r["query_start"]), int(r["query_end"])) for r in ck if r["verdict"] == "other"}; at = lambda r: next((k_ for k_, v in pl.items() if k_ == (r["transmission"], r["query_chrom"], r["donor_chrom"]) and int(r["query_start"]) < v[1] and int(r["query_end"]) > v[0]), None)
    A.fact(G, "in the shifted scans every run outside PAR1 has fewer differences from the own chromosome, except runs at the places of the last three runs, and each of these places returns", all(r["verdict"] == "PAR1" or r["whole_run_exact"] == "1" or int(r["own_differences"]) < int(r["donor_differences"]) for r in sr_ if r["verdict"] != "other") and {at(r) for r in ob} == set(pl) and all(r["verdict"] in ("PAR1", "inherited", "other") for r in sr_), SR)
    A.need(G, P, f"Outside PAR1 the own chromosome is closer in all these runs, except at the same {W[len(pl)]} places", SR); A.need(G, L, f"With the {win // 1000} kb windows shifted by {ks[0]}, {ks[1]} and {ks[2]} kb the first scan calls {ns_[0]}, {ns_[1]} and {ns_[2]} runs, and outside PAR1 the own chromosome is closer in all of them, except at the same {W[len(pl)]} places", SR)
    sec = {(a_, r["transmission"], r["length"], r["chrom"], r["start"]): r["found"] == "1" for a_, f_ in (("acrocentric", DI), ("other", DE)) for r in A.tsv(f_) if r["donor"] != "none"}; fr_, of_, cn = collections.defaultdict(list), collections.defaultdict(int), collections.defaultdict(collections.Counter)
    for r in A.tsv(FR): fr_[r["arms"], r["transmission"], r["length"]].append((r["query_chrom"], int(r["query_start"]), int(r["query_end"]), r["donor_chrom"]))
    fi_ = A.tsv(FI); A.fact(G, "both scans were run on the same planted stretches", {(r["arms"], r["transmission"], r["length"], r["chrom"], r["start"]) for r in fi_} == set(sec) and len(fi_) == len(sec), f"{FI}, {DI}, {DE}")
    for r in fi_:  # in order of position on every chromosome: of_ is the sum of the length changes before the stretch
        k_ = (r["arms"], r["transmission"], r["length"]); c_, a_, b_, o_c = r["chrom"], int(r["start"]), int(r["end"]), r["donor"].split("_")[-1]; f1 = hits(c_, a_, b_, o_c, fr_[k_]); u = of_[k_ + (c_,)]; f0 = hits(c_, a_ - u, b_ - u, o_c, pr_[r["transmission"]]); of_[k_ + (c_,)] += int(r["length_change"])
        z_ = cn[r["arms"], int(r["length"]) // 1000]; z_["n"] += 1; z_["first"] += f1; z_["any"] += f1 or sec[k_ + (c_, r["start"])]; z_["before"] += f1 and f0
    ac_, ot_ = [cn["acrocentric", k_] for k_ in (k1, k2, k3)], [cn["other", k_] for k_ in (k1, k2, k3)]; bf = sum(z_["before"] for z_ in ac_); f_ = lambda v, k_: [z_[k_] for z_ in v]
    A.fact(G, "no planted stretch on the other arms lies on a run that the first scan also calls without it, and the lengths have the same number of stretches on the acrocentric short arms", not any(z_["before"] for z_ in ot_) and len(set(f_(ac_, "n"))) == 1, FI)
    A.need(G, P, "The first scan finds {}, {} and {} of the same {} stretches".format(*f_(ac_, "first"), ac_[0]["n"]) + f" of {k1}, {k2} and {k3} kb on the acrocentric short arms ({bf} of these {sum(f_(ac_, 'first'))} lie on a run that it also calls without them), and " + "{} of {}, {} of {} and {} of {} on the other arms, each with a run on the chromosome of the donor".format(*(z_[k_] for z_ in ot_ for k_ in ("first", "n"))), f"{FI}, {FR}")
    A.need(G, P, "At least one of the two scans finds {}, {} and {} on the acrocentric short arms, and {}, {} and {} on the other arms".format(*f_(ac_, "any"), *f_(ot_, "any")), f"{FI}, {FR}, {DI}, {DE}"); A.need(G, L, "At least one of the two scans finds {:.0f}%, {:.0f}% and {:.0f}%".format(*(100 * z_["any"] / z_["n"] for z_ in ac_)) + f" of the exchanges of {k1}, {k2} and {k3} kb that we placed on the acrocentric short arms", f"{FI}, {FR}, {DI}")
    A.fact(G, "the shift program moves the windows by adding bases in front of every contig of the child, and the shifts of the text are the ones submitted", 'b"N" * int(sys.argv[3])' in A.raw(SW) and shf == [500, 1000, 1500], SW)
    rg = A.tsv(RG); ng = sum(int(r["N_bp"]) > 0 for r in rg); A.fact(G, "the gap table holds both copies of the five acrocentric short arms of the three transmitting parents and the scanned copy of PAN028", collections.Counter(r["sample"] for r in rg) == {"PAN010": 10, "PAN011": 10, "PAN027": 10, "PAN028": 5}, RG)
    A.need(G, P, f"it recovers {pc0(k2)}% of those of {k2} kb and {pc0(k3)}% of those of {k3} kb, but {pc0(k1)}% of those of {k1} kb, and it cannot see into the assembly gaps that interrupt {ng} of the {len(rg)} rDNA arrays compared", f"{DI}, {RG}")
    A.need(G, L, f"It finds {pc0(k2)}% of {k2} kb and {pc0(k3)}% of {k3} kb exchanges that we placed at random on the acrocentric short arms, and {pc0(k1)}% of {k1} kb exchanges. It cannot see into the assembly gaps that interrupt {ng} of the {len(rg)} ribosomal DNA arrays compared", f"{DI}, {RG}")
    A.need(G, P, f"is PAR1 ({kb_(par)} kb in {W[len(par)]} runs, Extended Data", sr); A.need(G, P, f"Across {kb_(par)} kb in {W[len(par)]} runs the paternal Xp of PAN027 (mother)", sr)
    A.need(G, L, f"the only exchange between non-homologous chromosomes is PAR1 ({W[len(par)]} runs, {kb_(par)} kb)", sr)
    pr = sorted(par, key=lambda r: r["run_id"])
    A.need(G, P, f"at mean identity {float(pr[0]['mean_inter_identity']):.5f} and {float(pr[1]['mean_inter_identity']):.5f}, and his Xp at {float(pr[0]['mean_same_identity']):.3f} and {float(pr[1]['mean_same_identity']):.3f}", FT)
    mr = {tuple(l.split("\t")[1:3]): l.split("\t")[3:5] for l in A.raw(D + "own_paper_numbers.tsv").splitlines() if l.startswith("merqury\t")}; MN = D + "own_paper_numbers.tsv"
    A.need(G, P, f"The {W[len(par)]} runs carry {mr[('PAR1', 'query')][0]} Merqury error k-mers", MN); A.need(G, P, f"in PAN027 and {mr[('PAR1', 'donor')][0]} in PAN011, against {mr[('PAR1', 'query')][1]} and {mr[('PAR1', 'donor')][1]} expected from each haplotype's genome-wide rate", MN)
    A.need(G, L, f"They carry {mr[('PAR1', 'query')][0]} on the transmitted side and {mr[('PAR1', 'donor')][0]} on the donor side, against {mr[('PAR1', 'query')][1]} and {mr[('PAR1', 'donor')][1]} expected", MN)
    ao3 = [r for r in out if r["category"] == "acro_other"]; A.fact(G, "the runs between an acrocentric short arm and another chromosome are identical to the own chromosome over their whole length", all(r["whole_run_exact"] == "1" for r in ao3), FT)
    A.need(G, L, f"The corrected scan still calls {W[len(ao3)]} runs between an acrocentric short arm and another chromosome, and in all {W[len(ao3)]} the sequence is identical to the parent's own chromosome over the whole run", FT)
    CS = D + "acro_other_censat.tsv"; cs = A.tsv(CS); lab = {(r["query_arm"], r["donor_arm"]): {x["annotation"] for x in cs if (x["transmission"], x["run_id"]) == (r["transmission"], r["run_id"])} for r in ao3}
    A.fact(G, "each side of the three runs lies whole in one annotation record: beta satellite (chr1q-chr22p), human satellite 3 (chr1q-chr13p), centromeric transition (chr13p-chr4p)", lab == {("chr1_q", "chr22_p"): {"bSat"}, ("chr1_q", "chr13_p"): {"HSat3"}, ("chr13_p", "chr4_p"): {"ct"}} and len(cs) == 2 * len(ao3) and all(int(x["overlap_bp"]) == int(x["interval"].split("-")[1]) - int(x["interval"].split(":")[1].split("-")[0]) for x in cs), f"{CS}, {FT}")
    A.need(G, L, f"{W[2].capitalize()} of them lie in satellite arrays on both sides (beta satellite between chr1q and chr22p, human satellite {A.lit('3', E[2])} between chr1q and chr13p)", CS)
    A.need(G, L, f"The final scan still calls {len(aa)} such runs in the {W[3]} transmissions, but in all but {W[len(oth)]} the transmitted sequence is identical or closer to the parent's own chromosome", FT); A.fact(G, "the runs where the other chromosome is closer are all between acrocentric short arms", {r["category"] for r in oth} == {"acro_acro"}, FT)
    ACRO = {f"chr{c}_p" for c in (A.grab(M + "margins.log", r"acrocentric short arm = chr([\d/]+) window").split("/"))}
    sc = D + "final33_tiers.final.tsv"; tiers = A.tsv(sc); arms = lambda r: set(r["arms"].split(","))
    rt = [r for r in tiers if arms(r) == {f"chr{c}_p" for c in (13, 14, 15, 21, 22)} or arms(r) == {"chrX_p", "chrY_p"}]; A.fact(G, "two communities hold only the acrocentric short arms and only the PAR1 arms (chrXp, chrYp)", len(rt) == 2, sc)
    rs = {f"{float(r['ratio']):.2f}" for r in rt}; p2 = next(r for r in tiers if arms(r) == {"chrX_q", "chrY_q"}); ot = [float(r["ratio"]) for r in tiers if r not in rt and r is not p2]
    A.fact(G, "acrocentric short arms and PAR1 have the same ratio", len(rs) == 1, sc)
    A.need(G, P, f"On the acrocentric short arms and in PAR1, copies on different arms are as similar as alleles (ratio {rs.pop()} in both). The ratio is {float(p2['ratio']):.2f} in PAR2 and {min(ot):.1f} to {max(ot):.1f} in the {A.WORD[len(ot)]} other communities of two or more arms", sc)
    alpha = 1 - 0.95; ub = -math.log(alpha) / 3; ntr = len({r["transmission"] for r in ft}); A.fact(G, "no event outside PAR1 in the three true transmissions", ntr == 3 and all(r["chrom"] == "chrX" for r in dr), DR)
    A.need(G, P, f"give a Poisson {CI}% upper bound of {ub:.1f} detectable event per transmission (-\\ln {alpha:.2f}/{ntr})", DR)

    # ---- margins (final scan on the corrected assemblies, original scan on v1.1, released v1.3.1)
    ms = A.tsv(M + "margins_summary.tsv"); MSS = M + "margins_summary.tsv"; row = lambda st_, t_, rg: next(r for r in ms if (r["state"], r["transmission"], r["region"]) == (st_, t_, rg)); TR = ("pat", "mat", "kid")
    wm = [int(row("v132", t_, "all")["windows_with_margin"]) for t_ in TR]; sc_ = [int(row("v132", t_, "all")["scored"]) for t_ in TR]; w11 = [int(row("v11", t_, "all")["windows_with_margin"]) for t_ in TR]
    neg = [int(row("v132", t_, "all")["n_margin_lt_0"]) for t_ in TR]; sub = [row("v132", t_, "subtel500") for t_ in TR]; fa = [neg[i] / wm[i] for i in range(3)]; fs = [int(sub[i]["n_margin_lt_0"]) / int(sub[i]["windows_with_margin"]) for i in range(3)]
    cx = A.tsv(D + "margin_axis_cut.tsv"); cut = {r["cut"] for r in cx}; A.fact(G, "one axis cut for the three transmissions", len(cut) == 1, D + "margin_axis_cut.tsv"); cut = cut.pop()
    sb = A.grab(M + "margins.log", r"window inside (\d+) bp of a contig end", int); ql = [float(x) for x in A.grab(M + "margins.log", r"quantiles \(([\d., ]+)\)").split(", ")]
    A.need(G, P, f"Genome-wide, among the {win // 1000} kb windows of each transmitted haplotype", MSS)
    A.need(G, P, f"({min(wm):,}-{max(wm):,} per transmission), {pct(min(fa))}-{pct(max(fa))}% have a negative margin, as do {pct(min(fs), 1)}-{pct(max(fs), 1)}% of those within {kb(sb)} kb of a chromosome end", MSS)
    for i, (t_, who) in enumerate(zip(TR, ("PAN011 to PAN027", "PAN010 to PAN027", "PAN027 to PAN028"))):
        s_ = sub[i]; tailq = f"{wm[i]:,} | " + " | ".join(f"{float(cx[i][f'q{x:g}']):.3f}" for x in ql) + f" | {neg[i]:,} ({pct(fa[i])}%)"
        A.need(G, L, f"| {who} | {tailq} | {int(s_['n_margin_lt_0']):,} ({pct(fs[i], 1)}% of {int(s_['windows_with_margin']):,}" + (" end windows)" if i == 0 else ")"), MSS)
    A.need(G, L, f"| transmission (corrected assemblies) | windows with both matches | {100 * ql[0]:g}% quantile | {100 * ql[1]:g}% quantile | {100 * ql[2]:g}% quantile | median | windows with a negative margin | of these in the {kb(sb)} kb chromosome ends |", MSS)
    ratio = [fs[i] / fa[i] for i in range(3)]; ties = [int(row("v132", t_, "all")["n_margin_eq_0"]) for t_ in TR]
    A.need(G, L, f"Negative margins are {min(ratio):.1f} to {max(ratio):.1f} times more frequent in the {kb(sb)} kb chromosome ends than genome-wide, and a further {min(ties):,} to {max(ties):,} windows per transmission tie at a margin of exactly {A.lit('0', E[4])}", MSS)
    A.need(G, L, f"We computed it for every {win // 1000} kb window of the three transmitted haplotypes that aligned to any non-homologous chromosome of the transmitting parent ({sc_[0]:,}, {sc_[1]:,} and {sc_[2]:,} windows from PAN011 (grandfather) to PAN027 (mother), from PAN010 (grandmother) to PAN027, and from PAN027 to PAN028 (granddaughter), of which {wm[0]:,}, {wm[1]:,} and {wm[2]:,} have a match on both sides)", MSS)
    A.need(G, L, f"with the margin axis cut at {cut} ({cx[0]['windows_below_cut']}, {cx[1]['windows_below_cut']} and {cx[2]['windows_below_cut']} windows lie below it)", D + "margin_axis_cut.tsv")
    A.fact(G, "the windows with both classes of the axis-cut table equal those of the margin summary", [int(r["windows_with_both_classes"]) for r in cx] == wm, D + "margin_axis_cut.tsv")
    # candidates: percentiles and margins
    c11 = [cand("v11", x) for x in ("chr9q_tract", "chr5q_tract_12kb", "chr5q_tract_28kb", "chr5q_tract_kid_30kb")]; c132 = [cand("v132", x) for x in ("chr9q_tract", "chr5q_tract_12kb", "chr5q_tract_28kb", "chr5q_tract_kid_30kb")]; pc = lambda r: float(r["rank_percentile"])
    A.fact(G, "the four candidates have positive margins on the corrected assemblies and non-positive on v1.1", all(float(r["margin"]) > 0 for r in c132) and all(float(r["margin"]) < 0 for r in c11), M + "margins_items.tsv")
    mg = lambda r, d=4: f"{float(r['margin']):.{d}f}"
    A.need(G, L, f"had a margin of {mg(c11[0])} ({c11[0]['rank_windows_le_margin']} windows of {w11[0]:,} as low or lower, {ordn(pc(c11[0]), 2)} percentile) and the two chr5q tracts {mg(c11[1])} and {mg(c11[2])} ({ordn(pc(c11[1]), 2)} and {ordn(pc(c11[2]), 2)} percentiles)", M + "margins_items.tsv")
    A.need(G, L, f"had {mg(c11[3], 3)} ({c11[3]['rank_windows_le_margin']} windows of {w11[2]:,}, {ordn(pc(c11[3]), 2)} percentile)", M + "margins_items.tsv")
    r131 = cand("rel131", "chr9q_tract"); A.need(G, L, f"the chr9q tract had {mg(r131)} ({ordn(pc(r131), 2)} percentile)", M + "margins_items.tsv")
    A.need(G, L, f"because the homolog now matches at identity {min(float(r['mean_same_identity']) for r in c132):.4f}", M + "margins_items.tsv")
    A.need(G, L, f"The chr9q tract has {float(c132[0]['margin']):+.4f} ({ordn(pc(c132[0]), 1)} percentile) and the chr5q tracts of PAN027 {float(c132[1]['margin']):+.4f} and {float(c132[2]['margin']):+.4f} ({ordn(pc(c132[1]), 1)} and {ordn(pc(c132[2]), 1)} percentiles)", M + "margins_items.tsv")
    A.need(G, A.LETTER, f"(same-chromosome identity {float(c11[3]['mean_same_identity']):.3f})", M + "margins_items.tsv")
    r132 = [r for r in itm if r["state"] == "v132" and r["kind"].startswith("run_")]; kinds = collections.Counter(r["kind"] for r in r132)
    A.fact(G, "the run items of the margin table are the runs of the run table", len(r132) == n and kinds["run_acro_acro"] == len(aa) and kinds["run_PAR_XY"] == len(par), M + "margins_items.tsv")
    A.need(G, L, f"The {len(r132)} runs of the final scan have run margins from {min(float(r['margin']) for r in r132):.3f} to {max(float(r['margin']) for r in r132):.4f} and lie at or below the {ordn(max(map(pc, r132)), 2)} percentile of their transmission, although {len(ex) + len(near)} of them are the inherited copy", M + "margins_items.tsv")
    A.need(G, L, f"In the true transmissions, where it is present, {len(ex) + len(near)} of the {len(out)} runs outside PAR1 are the inherited copy.", sr)
    TH = 0.01; A.fact(G, "the margin of each of the two chr5q candidates of PAN027 in the original scan is at most 1% in absolute value", all(abs(float(r["margin"])) <= TH for r in c11[1:3]), M + "margins_items.tsv")
    A.need(G, L, f"The margin was {pct(TH, 0)}% or less", M + "margins_items.tsv")

    # ---- sensitivity to the FastGA frequency (release v1.1) and the chr5q homolog
    cmpf = A.raw(F + "fig5_cnd_runs_compare.txt"); secs = {m.group(1): m.group(2) for m in re.finditer(r"^== PAN027pat_vs_PAN011_joint (f\d+_v11 vs f\d+_v11)\n(.*?)(?=^== |\Z)", cmpf, re.M | re.S)}
    thr = sorted({int(x) for s_ in secs for x in re.findall(r"f(\d+)_v11", s_)}); k32, k48, k96 = (f"f{x}_v11" for x in thr[:3])
    only = lambda s_, side: {tuple(l.split("\t")[1:5]) for l in s_.splitlines() if l.startswith(side + "_only\t")}
    c28 = ("chr5", "182052000", "182080000", "28000"); c9 = ("chr9", "136168000", "136188000", "20000")
    A.fact(G, "the 28 kb chr5q/chr1p run is in f32 and not in f48 (A only), and in f96 and not in f48 (B only)", c28 in only(secs[f"{k32} vs {k48}"], "A") and c28 in only(secs[f"{k48} vs {k96}"], "B"), F + "fig5_cnd_runs_compare.txt")
    A.fact(G, "the chr9q/chr3q run is in f48 and not in f96, and equal in f32 and f48", c9 in only(secs[f"{k48} vs {k96}"], "A") and c9 not in only(secs[f"{k32} vs {k48}"], "A") | only(secs[f"{k32} vs {k48}"], "B"), F + "fig5_cnd_runs_compare.txt")
    fs_ = A.tsv(F + "fastga_chr5_f.summary.tsv"); v11 = [r for r in fs_ if r["version"] == "v11"]; fr = [int(r["freq"]) for r in v11]; full = [int(r["freq"]) for r in v11 if r["tend"] == max(r["tend"] for r in v11)]
    A.fact(G, "at every frequency the alignment is at identity 1.0000 and from the lowest full-length frequency to the highest it reaches the contig end", all(float(r["identity"]) == 1 for r in v11) and full == [x for x in fr if x >= min(full)], F + "fastga_chr5_f.summary.tsv")
    idn = min(float(r["identity"]) for r in v11); fsrc = F + "fastga_chr5_f.summary.tsv"
    dg = [r["query_matches"] for r in A.tsv(D + "diag.chr5a.v11.cols1-3.tsv")]; own, don = dg.count("own"), dg.count("donor"); A.fact(G, "every diagnostic site of the chr5q tract is like the own copy or like the donor copy", own + don == len(dg), D + "diag.chr5a.v11.cols1-3.tsv")
    dg2 = [r["query_matches"] for r in A.tsv(D + "diag.chr5a.v131.cols1-3.tsv")]; A.fact(G, "the v1.3.1 coordinates give the same counts of diagnostic sites", (dg2.count("own"), dg2.count("donor")) == (own, don), D + "diag.chr5a.v131.cols1-3.tsv")
    dl = (A.ROOT / D / "diag.chr5a.v11.log").read_text(); dq = re.search(r"query (\S+):(\d+)-(\d+) (\d+) bp; own (\S+):(\d+)-(\d+); donor (\S+):(\d+)-(\d+)", dl); ids = re.findall(r"alignments 1: 0-(\d+)\([+-]\) id=([\d.]+)", dl)
    mm = re.search(r"minimap2-([\d.]+)/bin/minimap2", (A.ROOT / "scripts/pedigree/fig5_v131_check/diag_sites.sbatch").read_text())[1]; qbp = int(dq[4])
    A.fact(G, "both diagnostic alignments cover the whole tract and the log counts the same sites as the table", all(int(e) == qbp for e, _ in ids) and len(ids) == 2 and f"covered_by_both={qbp}\tquery_like_own={own}\tquery_like_donor={don}\tneither=0" in dl, D + "diag.chr5a.v11.log")
    A.need(G, L, f"It matches the tract of PAN027 (mother) at {own} diagnostic sites against {don} for chr1p", D + "diag.chr5a.v11.cols1-3.tsv"); A.need(G, L, f"At threshold {min(full)} the chr5q homolog reaches the last base of its contig at identity {idn:.4f}", fsrc)

    # ---- permuted parent-child pairs
    pp = {"first": A.tsv(D + "perm_pat_vs_PAN010.runs.tsv.xz"), "second": A.tsv(D + "perm_mat_vs_PAN011.runs.tsv.xz")}; PS = f"{D}perm_pat_vs_PAN010.runs.tsv.xz, {D}perm_mat_vs_PAN011.runs.tsv.xz"
    def cls(r):
        a, b = r["query_chrom"] in {c.replace("_p", "") for c in ACRO}, r["target_chrom"] in {c.replace("_p", "") for c in ACRO}
        return "PAR" if r["category"] == "PAR_XY" else "aa" if a and b else "ao" if a or b else "non"
    ps = {w: collections.defaultdict(lambda: [0, 0]) for w in pp}
    for w, rs_ in pp.items():
        for r in rs_: ps[w][cls(r)][0] += 1; ps[w][cls(r)][1] += num(r["bp"])
    A.fact(G, "the run category column agrees with the chromosome classes (acrocentric-acrocentric, acrocentric-other, other-other, PAR)", all(cls(r) == {"acro_acro": "aa", "acro_other": "ao", "PAR_XY": "PAR", "other_nonacro": "non", "chr9_chr3_candidate": "non", "chr21_chr4_candidate": "ao"}[r["category"]] for rs_ in pp.values() for r in rs_), PS)
    f1, f2 = ps["first"], ps["second"]; tr_ = lambda t, c: (len(trk(t, c)), kb_(trk(t, c))); aaP, aaM, aoP = tr_("pat", "acro_acro"), tr_("mat", "acro_acro"), tr_("pat", "acro_other"); nonT = [r for r in ft if r["category"] == "other_nonacro"]
    A.fact(G, "the only run between non-acrocentric chromosomes of the true transmissions is an inherited copy, and the true maternal transmission has no run between an acrocentric short arm and another chromosome", len(nonT) == 1 and inh(nonT) and tr_("mat", "acro_other")[0] == 0, FT)
    A.need(G, P, f"The first pair gives {f1['non'][0]} runs between non-acrocentric chromosomes ({kb(f1['non'][1])} kb) and the second {f2['non'][0]} ({kb(f2['non'][1])} kb), against {W[len(nonT)]} ({kb_(nonT)} kb, an inherited copy) in the {W[ntr]} true transmissions", f"{PS}, {FT}")
    A.need(G, P, f"Runs between acrocentric short arms number {f1['aa'][0]} ({kb(f1['aa'][1])} kb) and {f2['aa'][0]} ({kb(f2['aa'][1])} kb), against {aaP[0]} and {aaM[0]} in the true paternal and maternal transmissions, and runs between an acrocentric short arm and another chromosome {f1['ao'][0]} ({kb(f1['ao'][1])} kb) and {f2['ao'][0]} ({kb(f2['ao'][1])} kb), against {aoP[0]} ({aoP[1]} kb) and none", f"{PS}, {FT}")
    cc = A.tsv(CC); pk = {w: [r for r in cc if r["transmission"] == t and r["category"] != "PAR_XY"] for w, t in (("first", "pat_vs_PAN010"), ("second", "mat_vs_PAN011"))}; po = {w: sum(r["verdict"] == "other" for r in v) for w, v in pk.items()}
    A.fact(G, "the direct comparison holds every run of the two permuted pairs", all(sorted((r["query_chrom"], r["query_start"], r["query_end"]) for r in cc if r["transmission"] == t) == sorted((r["query_chrom"], r["query_start"], r["query_end"]) for r in pp[w]) for w, t in (("first", "pat_vs_PAN010"), ("second", "mat_vs_PAN011"))), f"{PS}, {CC}")
    cmpr = f"the other chromosome is closer in {po['first']} of {len(pk['first'])} runs of the first pair and {po['second']} of {len(pk['second'])} of the second, against {len(oth)} of {len(out)} in the true transmissions"; both(cmpr, f"{CC}, {FT}")
    A.need(G, P, f"The second pair also joins the PAR1 of PAN027 to the chrY of PAN011 ({f2['PAR'][0]} runs, {kb(f2['PAR'][1])} kb)", PS); A.need(G, L, f"The second pair also joins the PAR1 of PAN027 to the chrY of PAN011 ({f2['PAR'][0]} runs, {kb(f2['PAR'][1])} kb)", PS)
    A.need(G, L, f"Runs between non-acrocentric chromosomes number {f1['non'][0]} ({kb(f1['non'][1])} kb) in the first pair and {f2['non'][0]} ({kb(f2['non'][1])} kb) in the second, against {W[len(nonT)]} ({kb_(nonT)} kb, an inherited copy) in the {W[ntr]} true transmissions", f"{PS}, {FT}")
    A.need(G, L, f"Runs between acrocentric short arms number {f1['aa'][0]} and {f2['aa'][0]}, against {aaP[0]} and {aaM[0]} in the true paternal and maternal transmissions", f"{PS}, {FT}")
    c15 = [r for r in pp["first"] if r["query_chrom"] == "chr1" and r["target_chrom"] == "chr5"]; c93 = [r for r in pp["first"] if r["query_chrom"] == "chr9" and r["target_chrom"] == "chr3"]; A.fact(G, "the first pair has one chr9 to chr3 run", len(c93) == 1, PS)
    s15, i15 = [float(r["mean_same_identity"]) for r in c15], [float(r["mean_inter_identity"]) for r in c15]; A.fact(G, "the five chr1 to chr5 runs reach her chr5q at one identity to three decimals", len({f"{x:.3f}" for x in i15}) == 1, PS); r93 = c93[0]; q93 = int(r93["query_start"]), int(r93["query_end"])
    A.need(G, P, f"{W[len(c15)]} runs from the chr1p of PAN027 to the chr5q of PAN010 (identity {min(s15):.3f}-{max(s15):.3f} to her chr1p and {i15[0]:.3f} to her chr5q), and {W[len(c93)]} run of {kb(num(r93['bp']))} kb from chr9q to chr3q ({float(r93['mean_same_identity']):.4f} to her chr9q and {float(r93['mean_inter_identity']):.4f} to her chr3q)", PS)
    A.need(G, L, f"chr1p/chr5q ({len(c15)} runs) and chr9q/chr3q ({W[len(c93)]} run at {q93[0] / 1e6:.3f}-{q93[1] / 1e6:.3f} Mb of the v1.3.2 assembly", PS)
    A.need(G, L, f"at identity {min(s15):.3f}-{max(s15):.3f} and {float(r93['mean_same_identity']):.4f}, but her chr5q and chr3q matched better ({i15[0]:.3f} and {float(r93['mean_inter_identity']):.4f})", PS)

    # ---- the chr9q end of PAN011 joined to the assembly, the individuals, Referee #5
    fx = F + "g1_manual_fixes_minimal.tsv"; fr_ = next(r for r in A.tsv(fx) if r["version"] == "v131" and r["sample"] == "PAN011" and r["step"] == "end_replace")
    gap = num(re.search(r"released ([\d,]+)\)", fr_["reason"]).group(1)) - int(fr_["pos"]); anch = A.grab(F + "g1_end_replace.py", r"a = r\[pos - (\d+):pos\]", int)
    fixes = [r for r in A.tsv(fx) if r["version"] == "v131"]; ends_ = {(r["sample"], r["contig"]) for r in fixes if r["step"] in ("end_replace", "tip_trim")}; nend = len(ends_)
    A.fact(G, "every other manual fix of version 1.3.1 lies on a contig of one of these ends", all((r["sample"], r["contig"]) in ends_ for r in fixes), fx)
    both(f"We also fixed {W[nend]} chromosome ends", fx)
    A.need(G, P, f"on the {W[len(pp)]} parent-child pairs of this family that did not transmit the query copy", PS); A.need(G, L, f"on the {W[len(pp)]} permuted pairs that this family allows", PS)
    A.need(G, L, f"joined to the assembly {gap:,} bp before its first difference from the released sequence, over a {kb(anch)} kb anchor identical to the assembly", f"{fx}, {F}g1_end_replace.py")
    ni = len(A.tsv("data/hprcv2.sample_superpopulation.tsv")); A.need(G, L, f"organized into communities across {ni} individuals", "data/hprcv2.sample_superpopulation.tsv")

    # ---- Extended Data Fig. 7 legend
    e7 = xl("submission/source_data/Source_Data_ED7.xlsx", "ED7b")[1:]; E7 = "submission/source_data/Source_Data_ED7.xlsx"
    inside = lambda s_: t0 <= s_ < t1; cor = [r for r in e7 if r[0] == "corrected"]
    tw7 = sorted({r[1] for r in cor if inside(r[1])}); inter = [r for r in cor if r[3] == "interchrom" and inside(r[1])]; h2, h1 = sum(r[4].startswith("PAN011#joint#h2_chr3") for r in inter), sum(r[4].startswith("PAN011#joint#h1_chr3") for r in inter)
    A.fact(G, "the tract windows of the legend are the windows of the graph dice table and every interchromosomal winner there is a chr3 copy", len(tw7) == tw and h1 + h2 == len(inter) == tw and all("_chr3" in r[4] for r in inter), E7)
    n19 = len({r[1] for r in cor if r[3] == "interchrom" and "chr19" in r[4] and not inside(r[1])}); cm = [r[5] for r in cor if r[3] == "same_chrom" and inside(r[1])]
    A.need(G, P, f"Best-match identity in {win // 1000} kb windows along the PAN027 paternal chr9q subtelomere", E7)
    H2_ = 2 if h1 == 0 else 1; A.fact(G, "one haplotype of the chr3q of PAN011 wins every tract window", 0 in (h1, h2), E7)
    A.need(G, P, f"falls across the shaded {tkb} kb tract", E7); A.need(G, P, f"his chr3q (haplotype {H2_} in all {W[tw]} tract windows, chr19 in {n19} windows outside the tract)", E7)
    A.need(G, P, f"Methods, {dor:.4f} to the PAN027 sequence in the tract", dsrc); A.need(G, P, f"matches at {sum(cm) / len(cm):.3f} across the tract (dice {dco:.4f})", f"{E7}, {dsrc}")
    A.need(G, P, f"the pink ribbon marks PAR1 ({kb_(par)} kb in {W[len(par)]} runs)", sr); A.need(G, P, f"matches the PAN011 chr9q at dice {dco:.4f} across the tract and his chr3q comes second ({dch3:.4f})", dsrc)
