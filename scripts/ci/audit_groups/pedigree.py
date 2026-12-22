"""Audit group `pedigree`: the WashU three-generation pedigree (PAN011 grandfather, PAN010 grandmother, PAN027 mother, PAN028 granddaughter).

Covers the paper sections "Direct test for exchange between non-homologous ends", "Pedigree direct-alignment windows", the legend of Extended Data
Fig. 7, and the letter sections "Referee #1 Major point 2" and "Referee #5 L229-230". Every value comes from a table of the final scan
(own centromere masks, corrected assemblies v1.3.2, 754-seed partition), the release README, a script or a log.
Sources: data/audit_sources/pedigree/ (MANIFEST.tsv lists origin host, path and md5, scripts/ci/audit_groups/make_pedigree_sources.py derives the rest),
scripts/pedigree/fig5_v131_check/cenfix/margins2/ (final margins), data/fig5_{v132,rel131}_*.class_winners*.tsv.gz (same md5 as the cluster files of the final scan).
The 21-mer and collinearity check and the minimap2 alignment of the 20 kb tract are derived by make_pedigree_sources.py from the v1.3.1 and v1.3.2 assemblies."""
import collections, hashlib, io, lzma, math, random, re, statistics


def run(A):
    P, L, G, E, W = A.PAPER, A.LETTER, "pedigree", A.EXEMPT, A.WORD
    D, F = "data/audit_sources/pedigree/", "scripts/pedigree/fig5_v131_check/"; M = F + "cenfix/margins2/"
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
    for ph in ("What we did. 1.", "(Data availability). 2.", "0.95. 3."): A.exempt(L, ph, E[4])

    # ---- parameters of the scan, from the logs and scripts that ran it
    LOG = D + "v132_scan_log_heads.log"; SIM = F + "fig5_similarity_s.sbatch"; PLOT = "submission/scripts/figures/fig5_ribbon_plotter.py"
    sw, im = A.grab(LOG, r"^sweepga ([\d.]+)$"), A.grab(LOG, r"^impg ([\d.]+)$")
    freq, piece, nmap = A.grab(LOG, r"frequency(\d+)\.piece", int), A.grab(LOG, r"piece(\d+)\.batches", int), A.grab(LOG, r"--num-mappings (\d+:\d+)")
    BT = {t: A.grab(LOG, rf"cid={c} raw=\S*batches(\d+)", int) for t, c in (("pat", "PAN027pat_vs_PAN011_joint"), ("mat", "PAN027mat_vs_PAN010_joint"), ("kid", "PAN028mat_vs_PAN027_joint"))}
    A.fact(G, "the PAN011 to PAN027 and PAN027 to PAN028 alignments ran in the same number of groups, the PAN010 to PAN027 alignment in fewer", BT["pat"] == BT["kid"] > BT["mat"], LOG)
    win, maxd = A.grab(SIM, r"--window-size (\d+)", int), A.grab(SIM, r"--max-depth (\d+)", int)
    minbp, minid = A.grab(PLOT, r"run\.bp >= ([\d_]+) and run\.mean_inter_identity", num), A.grab(PLOT, r"run\.mean_inter_identity >= ([\d.]+) and run\.donor", float)
    hif, pb, mer = A.grab(F + "build_hifiasm.sh", r"--branch ([\d.]+)"), A.grab(F + "pb_dv.sh", r"parabricks_([\d.]+)-1\.sif"), A.grab(F + "short_meryl.sbatch", r"meryl count k=(\d+)", int)
    mq, dup = A.grab(F + "edit_mapq.sh", r"bases_q20 \(MAPQ >= (\d+)\)", int), A.grab(F + "edit_longdv.py", r"int\(q20\) < ([\d.]+) \* int\(a\)", float)
    saved, run1 = A.grab(D + "chk_kid_g1.log", r"saved lines (\d+) md5", int), A.grab(D + "chk_kid_g1.log", r"run1 lines (\d+) md5", int)
    A.fact(G, "the saved sweepga output and the rerun with ALNtoPAF have the same lines (only saved 0, only run1 0)", saved == run1 and A.grab(D + "chk_kid_g1.log", r"only saved (\d+), only run1 \d+", int) == A.grab(D + "chk_kid_g1.log", r"only saved \d+, only run1 (\d+)", int) == 0, D + "chk_kid_g1.log")
    src = f"{LOG}, {SIM}, {PLOT}, {F}pb_dv.sh, {F}build_hifiasm.sh, {F}edit_mapq.sh, {F}edit_longdv.py"
    for ph in (f"We cut each query chromosome into equal pieces of at most {piece // 10 ** 6} Mb", f"in {W[BT['pat']]} groups of whole chromosomes ({W[BT['mat']]} for the transmission from PAN010 (grandmother)) with sweepga {sw}",
               f"frequency threshold {freq}, many-to-many mappings", f"({saved:,} of {run1:,} lines)", f"We filtered to {nmap} mapping classes and summarized the query in non-overlapping {win // 1000} kb windows",
               f"inter-chromosomal alignment depth above {maxd}", f"we computed impg {im}", f"We drew runs of at least {minbp // 1000} kb with mean identity at least {minid}", f"hifiasm {hif}, Flye", f"Parabricks {pb} DeepVariant"):
        A.need(G, P, ph, src)
    for ph in (f"We cut the query into {piece // 10 ** 6} Mb pieces", f"We filtered the alignments to {nmap} mappings and classified {win // 1000} kb windows", f"We drew runs of at least {minbp // 1000} kb at identity at least {minid}"): A.need(G, L, ph, src)
    both(f"Where fewer than {100 * dup:.0f}% of the short-read bases at a site had mapping quality {mq} or more", src)
    A.need(G, P, f"assembly {mer}-mers absent from the individual's Illumina reads", F + "short_meryl.sbatch")
    A.need(G, P, f"(assembly {mer}-mers absent from the person's Illumina reads) inside each run", F + "short_meryl.sbatch"); A.need(G, L, f"(assembly {mer}-mers absent from the person's Illumina reads) on both sides of each run", F + "short_meryl.sbatch")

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
    A.fact(G, "every canonical k-mer of the segment falls within chr1p", dk["kmer_in_chr1p"] == dk["kmer_total"], DK)
    A.need(G, P, f"(all {dk['kmer_total']:,} canonical {dk['kmer_k']}-mers of the last {dk['kmer_block_bp'] / 1000:.0f} kb fall within chr1p, and {dk['kmer_anti_diagonal_kmers']:,} of them lie on one anti-diagonal", DK)
    NS = "data/audit_sources/pedigree/pedigree_runs_N.tsv"; ns = A.tsv(NS); runs = A.tsv("data/audit_sources/pedigree/own_pedigree_runs.runs.tsv")
    A.fact(G, "the N table holds the query and donor interval of every run", len(ns) == 2 * len(runs) and {(r["run_id"], r["region"]) for r in ns} == {(r["run_id"], r[k]) for r in runs for k in ("query", "donor")}, NS)
    A.fact(G, "no interval holds an N or another non-ACGT base, and every interval was read in full", all(int(r["N_in"]) == 0 and int(r["nonACGTN_in"]) == 0 for r in ns) and all(int(r["len_read"]) == int(r["region"].rsplit("-", 1)[1]) - int(r["region"].rsplit(":", 1)[1].split("-")[0]) for r in ns), NS)
    RS = "data/audit_sources/pedigree/runs_read_span.tsv"; rsp = A.tsv(RS); iv = {}
    for r in rsp: iv.setdefault((r["run_id"], r["role"], r["region_v132"]), []).append(r)
    bst = lambda v, k, t="": max([int(r[k]) for r in v if r["dataset"].startswith(t)] or [0]); mg = int(re.search(r"interval plus (\d) kb", (A.ROOT / "scripts/pedigree/fig5_v131_check/runspan/runs_read_span.py").read_text())[1])
    mq = int(re.search(r"also at MAPQ >= (\d+)", (A.ROOT / "scripts/pedigree/fig5_v131_check/runspan/runs_read_span.py").read_text())[1]); VER = A.EXEMPT[1]
    A.need(G, P, f"counted on the winnowmap {A.lit('2.03', VER)} alignments of each person's reads to version {A.lit('1.3.1', VER)} after lifting the intervals with the release chain", "scripts/pedigree/fig5_v131_check/runspan/runs_read_span.py")
    A.exempt(L, "no interval differs between versions 1.3.1 and 1.3.2", VER)
    VC = "data/audit_sources/pedigree/pedigree_runs_vcf.tsv"; vc = A.tsv(VC)
    A.fact(G, "the read-span table covers the same intervals as the N table, no interval has an insertion or deletion between v1.3.1 and v1.3.2 and none overlaps any release VCF record", set(k[2] for k in iv) == {r["region"] for r in ns} and len(iv) == len(ns) and all(int(r["bp_changed_v131_v132"]) == 0 for r in rsp) and len(vc) == len(iv) and all(int(r["vcf_records"]) == 0 for r in vc), RS + " + " + VC)
    ont = [bst(v, "span5k_q20", "ont") for v in iv.values()]; nh = [k for k, v in iv.items() if bst(v, "span0_q20", "hifi") > 0]; nh5 = [k for k, v in iv.items() if bst(v, "span5k_q20", "hifi") > 0]; nhl = [int(v[0]["len"]) for k, v in iv.items() if bst(v, "span0_q20", "hifi") == 0]
    A.fact(G, "the best data set of every interval is an ONT one", [bst(v, "span5k_q20") for v in iv.values()] == ont, RS)
    A.need(G, L, f"Each of the {len(iv)} intervals is also spanned end to end, with {mg} kb on each side, by single ONT reads of the person who carries it at mapping quality {mq} or more (at least {min(ont)} reads per interval, median {statistics.median(ont):g} in the best data set), and {len(nh)} of them also by single HiFi reads ({len(nh5)} with {mg} kb on each side), which are too short for the others (median length of those intervals {statistics.median(nhl) / 1000:.0f} kb)", RS)
    A.need(G, P, f"None of the {len(ns)} run intervals ({len(runs)} runs, transmitted and donor side) contains an N, and each is spanned end to end, with {mg} kb on each side, by at least {min(ont)} single ONT reads of its carrier at mapping quality {mq} or more ({len(nh)} also by single HiFi reads, {len(nh5)} of them with {mg} kb on each side)", RS + " + " + NS)
    gap = [r for r in ns if int(r["N_in_pm50kb"]) > 0]; gc = {r["region"].split(":")[0] for r in gap}
    A.fact(G, "the N within 50 kb belong to one gap shared by two donor intervals of PAN011 chr14 haplotype 2", gc == {"PAN011#2#chr14"} and {r["role"] for r in gap} == {"donor"} and len({r["N_in_pm50kb"] for r in gap}) == 1, NS)
    A.need(G, L, f"All {len(runs)} runs of the final scan, on the transmitted and on the donor side, lie in sequence without any N ({len(ns)} intervals in the v1.3.2 assemblies)", NS)
    A.need(G, L, f"Within {int(re.search(r'a-(\d+),b\+', (A.ROOT / 'scripts/ci/pedigree_runs_N.py').read_text())[1]) // 1000} kb of the runs, the only gap is one of {int(gap[0]['N_in_pm50kb']):,} N on chr14 haplotype {gap[0]['region'].split('#')[1]} of PAN011 (grandfather), next to the donor side of {A.WORD[len(gap)]} acrocentric runs ({' and '.join(r['run_id'] for r in gap)})", NS)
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
    A.need(G, L, f"The two chr3q copies of PAN011 differ from the tract at {100 * ds[0]:.2f}% and {100 * ds[1]:.3f}% of aligned bases, and his chr9q at none", TP)
    A.need(G, L, f"The whole tract is present in {nw(q9)} of {len(q9)} chr9q ends and in {nw(q3)} of {len(q3)} chr3q ends of the {nas} assemblies", TF)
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

    # ---- the 51 runs of the final scan
    runs = A.tsv(D + "own_pedigree_runs.runs.tsv"); RS = D + "own_pedigree_runs.runs.tsv"; ST = D + "own_pedigree_runs.summary.tsv"; STAT = F + "pedigree_run_stats.py"
    asg = {r["ChromArm"]: r["Community"] for r in A.tsv("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")}
    A.fact(G, "the community columns of the run table are the 754-seed partition (data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv)", all(asg[r["query_arm"]] == r["query_community"] and asg[r["donor_arm"]] == r["donor_community"] for r in runs), RS)
    n = len(runs); bpall = sum(num(r["bp"]) for r in runs); k = sum(asg[r["query_arm"]] == asg[r["donor_arm"]] for r in runs)
    A.fact(G, "the within-community column of the run table equals the recount from the partition", k == sum(int(r["within"]) for r in runs), RS)
    z, nperm, seed = A.grab(STAT, r"def wilson\(k, n, z=([\d.]+)\)", float), A.grab(STAT, r"for _ in range\((\d+)\):", int), A.grab(STAT, r"random\.seed\((\d+)\)", int)
    i0, i1 = A.grab(STAT, r"\{null\[(\d+)\]:\.4f\}-", int), A.grab(STAT, r"-\{null\[(\d+)\]:\.4f\}", int); p_ = k / n; den = 1 + z * z / n; ctr = (p_ + z * z / (2 * n)) / den; hw = z * math.sqrt(p_ * (1 - p_) / n + z * z / (4 * n * n)) / den
    random.seed(seed); qa = [asg[r["query_arm"]] for r in runs]; da = [asg[r["donor_arm"]] for r in runs]; null = []
    for _ in range(nperm): random.shuffle(da); null.append(sum(x == y for x, y in zip(qa, da)) / n)
    null.sort(); ge = sum(v >= p_ for v in null); pv = (ge + 1) / (nperm + 1); nm = sum(null) / nperm
    cat = collections.defaultdict(lambda: [0, 0]); trn = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0]))
    for r in runs: cat[r["category"]][0] += 1; cat[r["category"]][1] += num(r["bp"]); trn[r["transmission"]][r["category"]][0] += 1; trn[r["transmission"]][r["category"]][1] += num(r["bp"])
    A.fact(G, "the three transmissions are PAN011 to PAN027 (pat), PAN010 to PAN027 (mat) and PAN027 to PAN028 (kid)", {(t_, r["query"][:6], r["donor"][:6]) for r in runs for t_ in [r["transmission"]]} == {("pat", "PAN027", "PAN011"), ("mat", "PAN027", "PAN010"), ("kid", "PAN028", "PAN027")}, RS)
    A.fact(G, "PAN011 to PAN027 has only PAR1, acrocentric and one acrocentric-to-interior run categories, the other two transmissions only acrocentric runs", set(trn["pat"]) == {"PAR_XY", "acro_acro", "acro_other"} and set(trn["mat"]) == set(trn["kid"]) == {"acro_acro"}, RS)
    A.fact(G, "the run table has no run between non-acrocentric chromosomes outside PAR1", "other_nonacro" not in cat and not any(x.endswith("_candidate") for x in cat), RS)
    pat, mat, kid = trn["pat"], trn["mat"], trn["kid"]; par = pat["PAR_XY"]; aa = cat["acro_acro"]; ao = cat["acro_other"]; sr = f"{RS}, {ST}"
    exc = [r for r in runs if not int(r["within"])]; A.fact(G, "one run joins arms of different communities", len(exc) == 1, RS); ex = exc[0]; qx = re.search(r":(\d+)-(\d+)$", ex["query"]); xs, xe = int(qx.group(1)), int(qx.group(2))
    A.fact(G, "that run joins the paternal chr1 of PAN027 (pericentromeric chr1q) to the chr22p of PAN011", ex["query"].startswith("PAN027#2#chr1:") and ex["donor_arm"] == "chr22_p" and ex["category"] == "acro_other", RS)
    A.need(G, P, f"Of the {n} runs of the three transmissions ({kb(bpall)} kb), {k} join arms of the same community ({k / n:.3f}, Wilson {CI}% CI {ctr - hw:.3f}-{ctr + hw:.3f})", f"{sr}, {STAT}")
    A.need(G, L, f"{k} of the {n} runs join arms of the same Leiden community ({k / n:.3f}, Wilson {CI}% CI {ctr - hw:.3f}-{ctr + hw:.3f})", f"{sr}, {STAT}")
    A.need(G, P, f"the {aa[0]} runs between acrocentric short arms and the {W[par[0]]} PAR1 runs", sr)
    A.need(G, P, f"The {W[len(exc)]} exception joins the chr1q pericentromeric region of the paternal chr1 of PAN027 at {xs / 1e6:.1f} Mb ({kb(xe - xs)} kb)", sr)
    A.need(G, P, f"are PAR1 ({kb(par[1])} kb) and acrocentric short arms ({pat['acro_acro'][0]} runs, {kb(pat['acro_acro'][1])} kb), and {W[pat['acro_other'][0]]} thin run of {kb(pat['acro_other'][1])} kb between an acrocentric short arm and the interior of chr1", sr)
    A.need(G, P, f"From PAN010 (grandmother) to PAN027 ({mat['acro_acro'][0]} runs, {kb(mat['acro_acro'][1])} kb) and from PAN027 to PAN028 (granddaughter) ({kid['acro_acro'][0]} runs, {kb(kid['acro_acro'][1])} kb) every run joins two acrocentric short arms", sr)
    A.need(G, L, f"the only runs between non-homologous chromosomes are PAR1 ({W[par[0]]} runs, {kb(par[1])} kb) and {pat['acro_acro'][0]} runs between acrocentric short arms ({kb(pat['acro_acro'][1])} kb)", sr)
    A.need(G, L, f"There is also {W[pat['acro_other'][0]]} thin run of {kb(pat['acro_other'][1])} kb between chr22p and the interior of chr1", sr)
    A.need(G, L, f"From PAN010 (grandmother) to PAN027 (mother), {mat['acro_acro'][0]} runs ({kb(mat['acro_acro'][1])} kb), all between acrocentric short arms", sr)
    A.need(G, L, f"From PAN027 (mother) to PAN028 (granddaughter), {kid['acro_acro'][0]} runs, all between acrocentric short arms ({kb(kid['acro_acro'][1])} kb)", sr)
    A.need(G, P, f"The null fraction has mean {nm:.3f} ({CI}% interval {null[i0]:.3f}-{null[i1]:.3f}), and {ge} of the {nperm:,} permutations reach the observed fraction (p = {pv:.4f})", STAT)
    A.need(G, L, f"expects {nm:.3f} ({CI}% interval {null[i0]:.3f}-{null[i1]:.3f}, p = {pv:.4f})", STAT); A.need(G, P, f"({nperm:,} permutations)", STAT)
    A.need(G, P, f"Across {kb(par[1])} kb in {W[par[0]]} runs the paternal Xp of PAN027 (mother)", sr)
    pr = sorted((r for r in runs if r["category"] == "PAR_XY"), key=lambda r: r["run_id"])
    A.need(G, P, f"at mean identity {float(pr[0]['mean_inter_identity']):.5f} and {float(pr[1]['mean_inter_identity']):.5f}, and his Xp at {float(pr[0]['mean_same_identity']):.3f} and {float(pr[1]['mean_same_identity']):.3f}", RS)
    mr = {tuple(l.split("\t")[1:3]): l.split("\t")[3:5] for l in A.raw(D + "own_paper_numbers.tsv").splitlines() if l.startswith("merqury\t")}; MN = D + "own_paper_numbers.tsv"
    A.fact(G, "outside PAR1 no Merqury error k-mer in the runs on either side", mr[("not_PAR1", "query")][0] == mr[("not_PAR1", "donor")][0] == "0", MN)
    nout = n - par[0]
    A.need(G, P, f"Outside PAR1 the {nout} runs carry no such k-mer on either side, against {mr[('not_PAR1', 'query')][1]} and {mr[('not_PAR1', 'donor')][1]} expected from each haplotype's genome-wide rate", MN)
    A.need(G, L, f"The {nout} runs outside PAR1 carry {mr[('not_PAR1', 'query')][0]} such k-mers on either side, against {mr[('not_PAR1', 'query')][1]} and {mr[('not_PAR1', 'donor')][1]} expected from each haplotype's genome-wide rate", MN)
    A.need(G, P, f"The {W[par[0]]} PAR1 runs carry {mr[('PAR1', 'query')][0]} such k-mers in PAN027 and {mr[('PAR1', 'donor')][0]} in PAN011 ({mr[('PAR1', 'query')][1]} and {mr[('PAR1', 'donor')][1]} expected)", MN)
    A.need(G, L, f"The {W[par[0]]} PAR1 runs carry {mr[('PAR1', 'query')][0]} on the transmitted side and {mr[('PAR1', 'donor')][0]} on the donor side, against {mr[('PAR1', 'query')][1]} and {mr[('PAR1', 'donor')][1]} expected", MN)
    A.need(G, L, f"For the {n} runs of the final scan we also counted", MN)
    ACRO = {f"chr{c}_p" for c in (A.grab(M + "margins.log", r"acrocentric short arm = chr([\d/]+) window").split("/"))}
    fl = collections.defaultdict(lambda: [0, set()])
    for r in runs:
        if r["query_arm"] in ACRO: x = fl[(r["transmission"], r["query_arm"])]; x[0] += 1; x[1].add(r["donor_arm"])
    A.need(G, P, f"the {len(fl)} transmitted acrocentric short arms with runs carry {min(v[0] for v in fl.values())} to {max(v[0] for v in fl.values())} runs each, from {min(len(v[1]) for v in fl.values())} to {max(len(v[1]) for v in fl.values())} donor short arms", sr)
    sc = D + "final33_tiers.final.tsv"; tiers = A.tsv(sc); arms = lambda r: set(r["arms"].split(","))
    rt = [r for r in tiers if arms(r) == {f"chr{c}_p" for c in (13, 14, 15, 21, 22)} or arms(r) == {"chrX_p", "chrY_p"}]; A.fact(G, "two communities hold only the acrocentric short arms and only the PAR1 arms (chrXp, chrYp)", len(rt) == 2, sc)
    rs = {f"{float(r['ratio']):.2f}" for r in rt}; p2 = next(r for r in tiers if arms(r) == {"chrX_q", "chrY_q"}); ot = [float(r["ratio"]) for r in tiers if r not in rt and r is not p2]
    A.fact(G, "acrocentric short arms and PAR1 have the same ratio", len(rs) == 1, sc)
    A.need(G, P, f"On the acrocentric short arms and in PAR1, copies on different arms are as similar as alleles (ratio {rs.pop()} in both). The ratio is {float(p2['ratio']):.2f} in PAR2 and {min(ot):.1f} to {max(ot):.1f} in the {A.WORD[len(ot)]} other communities of two or more arms", sc)
    alpha = 1 - 0.95; ub = -math.log(alpha) / len(trn); A.fact(G, "no event outside PAR1 and the acrocentric short arms in the three true transmissions", len(trn) == 3 and "other_nonacro" not in cat, RS)
    A.need(G, P, f"give a Poisson {CI}% upper bound of {ub:.1f} event per transmission (-\\ln {alpha:.2f}/{len(trn)})", RS)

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
    A.fact(G, "the run items of the margin table are the 51 runs of the run table", len(r132) == n and kinds["run_acro_acro"] == aa[0] and kinds["run_PAR_XY"] == par[0] and kinds["run_acro_other"] == ao[0], M + "margins_items.tsv")
    A.need(G, L, f"The {len(r132)} runs of the final scan have run margins from {min(float(r['margin']) for r in r132):.3f} to {max(float(r['margin']) for r in r132):.4f} and lie at or below the {ordn(max(map(pc, r132)), 2)} percentile of their transmission. {kinds['run_acro_acro']} join acrocentric short arms, {W[kinds['run_PAR_XY']]} are PAR1 and {W[kinds['run_acro_other']]} joins chr22p to the interior of chr1", M + "margins_items.tsv")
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

    # ---- chr21p example (corrected scan and released assemblies)
    R21, DICE_MIN = (4_586_000, 7_680_000), 0.9999
    def w21(path):
        wd = collections.defaultdict(dict)
        for r in A.tsv(path):
            if r["chrom"] == "PAN027#2#chr21" and R21[0] <= int(r["start"]) < R21[1]: wd[int(r["start"])][r["winner_class"]] = r
        return wd
    cw, rw = w21("data/fig5_v132_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz"), w21("data/fig5_rel131_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz")
    A.fact(G, "in every window of the corrected scan the same-chromosome match exists and no non-homologous match is closer", all("same_chrom" in v and not ("interchrom" in v and float(v["interchrom"]["estimated.identity"]) > float(v["same_chrom"]["estimated.identity"])) for v in cw.values()), "data/fig5_v132_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz")
    nd = sum(float(v["same_chrom"]["dice.similarity"]) >= DICE_MIN for v in cw.values()); nr = sum("same_chrom" in v for v in rw.values())
    rr = [r for r in itm if r["state"] == "rel131" and r["kind"].startswith("run_") and "chr21:" in r["interval"] and r["nonhomologous_chroms"] == "chr13" and R21[0] <= tr(r)[0] < R21[1]]
    A.need(G, P, f"In the {len(cw):,} windows of the paternal chr21p of PAN027 between {R21[0] / 1e6:.2f} and {R21[1] / 1e6:.2f} Mb the corrected scan finds the PAN011 chr21 in every window (dice at least {DICE_MIN} in {nd:,})", "data/fig5_v132_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz")
    A.need(G, P, f"finds his chr21 in {nr:,} of these windows and calls {len(rr)} runs ({kb(sum(tr(r)[1] - tr(r)[0] for r in rr))} kb) from this arm to his chr13p", f"data/fig5_rel131_PAN027pat_vs_PAN011_joint.class_winners.impg_similarity.tsv.gz, {M}margins_items.tsv")

    # ---- permuted parent-child pairs
    pp = {"first": A.tsv(D + "perm_pat_vs_PAN010.runs.tsv.xz"), "second": A.tsv(D + "perm_mat_vs_PAN011.runs.tsv.xz")}; PS = f"{D}perm_pat_vs_PAN010.runs.tsv.xz, {D}perm_mat_vs_PAN011.runs.tsv.xz"
    def cls(r):
        a, b = r["query_chrom"] in {c.replace("_p", "") for c in ACRO}, r["target_chrom"] in {c.replace("_p", "") for c in ACRO}
        return "PAR" if r["category"] == "PAR_XY" else "aa" if a and b else "ao" if a or b else "non"
    ps = {w: collections.defaultdict(lambda: [0, 0]) for w in pp}
    for w, rs_ in pp.items():
        for r in rs_: ps[w][cls(r)][0] += 1; ps[w][cls(r)][1] += num(r["bp"])
    A.fact(G, "the run category column agrees with the chromosome classes (acrocentric-acrocentric, acrocentric-other, other-other, PAR)", all(cls(r) == {"acro_acro": "aa", "acro_other": "ao", "PAR_XY": "PAR", "other_nonacro": "non", "chr9_chr3_candidate": "non", "chr21_chr4_candidate": "ao"}[r["category"]] for rs_ in pp.values() for r in rs_), PS)
    f1, f2 = ps["first"], ps["second"]
    A.need(G, P, f"The first pair gives {f1['non'][0]} runs between non-acrocentric chromosomes ({kb(f1['non'][1])} kb) and the second {f2['non'][0]} ({kb(f2['non'][1])} kb)", PS)
    A.need(G, P, f"Runs between acrocentric short arms number {f1['aa'][0]} ({kb(f1['aa'][1])} kb) and {f2['aa'][0]} ({kb(f2['aa'][1])} kb), against {pat['acro_acro'][0]} and {mat['acro_acro'][0]} in the true paternal and maternal transmissions, and runs from an acrocentric short arm to another chromosome number {f1['ao'][0]} ({kb(f1['ao'][1])} kb) and {f2['ao'][0]} ({kb(f2['ao'][1])} kb), against {pat['acro_other'][0]} ({kb(pat['acro_other'][1])} kb) in the true paternal transmission", f"{PS}, {RS}")
    A.need(G, P, f"The second pair also joins the PAR1 of PAN027 to the chrY of PAN011 ({f2['PAR'][0]} runs, {kb(f2['PAR'][1])} kb)", PS); A.need(G, L, f"The second pair also joins the PAR1 of PAN027 to the chrY of PAN011 ({f2['PAR'][0]} runs, {kb(f2['PAR'][1])} kb)", PS)
    A.need(G, L, f"Runs between non-acrocentric chromosomes number {f1['non'][0]} ({kb(f1['non'][1])} kb) in the first pair and {f2['non'][0]} ({kb(f2['non'][1])} kb) in the second, against {cat.get('other_nonacro', [0])[0]} in each of the {W[len(trn)]} true transmissions outside PAR1", f"{PS}, {RS}")
    A.need(G, L, f"Runs between acrocentric short arms number {f1['aa'][0]} and {f2['aa'][0]}, against {pat['acro_acro'][0]} and {mat['acro_acro'][0]} in the true paternal and maternal transmissions", f"{PS}, {RS}")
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
    A.need(G, L, f"({pat['acro_acro'][0]} runs and {kb(pat['acro_acro'][1])} kb from PAN011 (grandfather) to PAN027 (mother), {mat['acro_acro'][0]} runs and {kb(mat['acro_acro'][1])} kb from PAN010 (grandmother) to PAN027, {kid['acro_acro'][0]} runs and {kb(kid['acro_acro'][1])} kb from PAN027 to PAN028 (granddaughter))", sr)

    # ---- Extended Data Fig. 7 legend
    e7 = xl("submission/source_data/Source_Data_ED7.xlsx", "ED7b")[1:]; E7 = "submission/source_data/Source_Data_ED7.xlsx"
    inside = lambda s_: t0 <= s_ < t1; cor = [r for r in e7 if r[0] == "corrected"]
    tw7 = sorted({r[1] for r in cor if inside(r[1])}); inter = [r for r in cor if r[3] == "interchrom" and inside(r[1])]; h2, h1 = sum(r[4].startswith("PAN011#joint#h2_chr3") for r in inter), sum(r[4].startswith("PAN011#joint#h1_chr3") for r in inter)
    A.fact(G, "the tract windows of the legend are the windows of the graph dice table and every interchromosomal winner there is a chr3 copy", len(tw7) == tw and h1 + h2 == len(inter) == tw and all("_chr3" in r[4] for r in inter), E7)
    n19 = len({r[1] for r in cor if r[3] == "interchrom" and "chr19" in r[4] and not inside(r[1])}); cm = [r[5] for r in cor if r[3] == "same_chrom" and inside(r[1])]
    A.need(G, P, f"Best-match identity in {win // 1000} kb windows along the PAN027 paternal chr9q subtelomere", E7)
    A.need(G, P, f"falls across the shaded {tkb} kb tract", E7); A.need(G, P, f"in {h2} and haplotype {H1} in {h1} of the {tw} tract windows, chr19 in {n19} windows outside the tract", E7)
    A.need(G, P, f"Methods, {dor:.4f} to the PAN027 sequence in the tract", dsrc); A.need(G, P, f"matches at {sum(cm) / len(cm):.3f} across the tract (dice {dco:.4f})", f"{E7}, {dsrc}")
    A.need(G, P, f"the pink ribbon marks PAR1 ({kb(par[1])} kb in {W[par[0]]} runs)", sr); A.need(G, P, f"matches the PAN011 chr9q at dice {dco:.4f} across the tract and his chr3q comes second ({dch3:.4f})", dsrc)
    A.need(G, P, f"the PAN027 chr1 ({xs / 1e6:.2f}-{xe / 1e6:.2f} Mb, {kb(xe - xs)} kb) to the PAN011 chr22p", sr)
