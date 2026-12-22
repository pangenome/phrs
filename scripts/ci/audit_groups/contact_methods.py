"""Audit group contact_methods: Methods of the human contact analysis (Hi-C, Pore-C and CiFi pipeline, read-level simulation, depth calibration, Hi-C with uniquely mapped reads)
and the letter's Referee #3 Major point 3. Every value is read from the final-set sources: the simulation chain FIN (simhic_final33, final calls w500final33.f773342, copies in
data/audit_sources/contact_methods/, made by scripts/ci/audit_groups/make_contact_methods_sources.sh), the final contact tests of the repository
(scripts/hic/bw_mantel_pairsets.tsv, paper_prep/_brainstorming/final33_contact/armcov/, data/final33/) and the scripts and logs that ran them."""
import itertools, math, re
import numpy as np
from decimal import Decimal, ROUND_HALF_UP
from scipy.stats import rankdata, spearmanr

G = "contact_methods"
D = "data/audit_sources/contact_methods/"
SC = D + "numbers_files/similarity_contact_sources/"
SN = D + "numbers_files/sim_hic_null/"
LOG = SC + "sim_log_lines.tsv"
SIMRUN = "scripts/hic/simrerun/run_simchain.sh"
hap = lambda s: re.sub(r"_(MATERNAL|PATERNAL)", "", s)  # chr10_PATERNAL_q -> chr10_q
mb = lambda bp, d=2: str((Decimal(bp) / Decimal(10 ** 6)).quantize(Decimal(1).scaleb(-d), ROUND_HALF_UP))  # megabases, decimal rounding half up


def run(A):
    P, L, E = A.PAPER, A.LETTER, A.EXEMPT
    CONV, NAME = E[4], E[3]
    pc = lambda v, d=1: f"{100 * v:.{d}f}%"
    pf = lambda p: A.sci(p) if p < 1e-3 else f"{p:.2f}"  # p value of a permutation test as the text writes it
    g = A.grab

    # ---- software, from the environment listing, the logs of the final runs and the HiC-Pro files of the paper's Hi-C run
    tools = SC + "rerun_cifi.log.filtered"
    meta = D + "hicpro/porec_1.0-rebuilt.conda_meta.txt"
    env = lambda pkg: g(meta, rf"^{pkg}-(\d+(?:\.\d+)*)-")
    logv = lambda pkg: g(tools, rf"^\[20[^\]]*\] tools: (?:[^;]*; )*?{pkg} (\d+(?:\.\d+)*)")  # tools line of the CiFi rerun (pore-c-py, minimap2, pairtools, samtools, cooler)
    pcp, mm, pt, sa, co = (logv(x) for x in ("pore-c-py", "minimap2", "pairtools", "samtools", "cooler"))
    for pkg, v in (("pore-c-py", pcp), ("minimap2", mm), ("pairtools", pt), ("samtools", sa), ("cooler", co)):
        A.fact(G, f"{pkg} of the CiFi rerun log equals the version in the rebuilt paper environment", env(pkg) == v, meta + " + " + tools)
    verfile = D + "logs/upstream_HG002_50000.2955197.versions.txt"
    py, co2, npv, spv, pdv, skl = g(verfile, r"; (\d+\.\d+\.\d+ \d+\.\d+\.\d+ \d+\.\d+\.\d+ \d+\.\d+\.\d+ \d+\.\d+\.\d+ \d+\.\d+\.\d+); script md5").split()
    for pkg, v in (("python", py), ("cooler", co2), ("numpy", npv), ("scipy", spv), ("pandas", pdv)):
        A.fact(G, f"{pkg} of the final contact_stats run equals the version in the rebuilt paper environment", env(pkg) == v, meta + " + " + verfile)
    hp = {x: g(D + f"hicpro/{x}/hicpro_output/logs/001/build_raw_maps.log", r"/HiC-Pro_(\d+\.\d+\.\d+)/scripts/build_matrix") for x in ("HG002", "CHM13")}
    A.fact(G, "the Hi-C runs of HG002 and CHM13 used the same HiC-Pro", len(set(hp.values())) == 1, D + "hicpro/*/hicpro_output/logs/001/build_raw_maps.log")
    envs = {x: g(D + f"hicpro/{x}/hicpro_output/logs/001/mapping_step1.log", r"/usr/local/anaconda/envs/(HiC-Pro_v[\d.]+)/bin/bowtie2 ") for x in ("HG002", "CHM13")}
    image = D + "hicpro/hicpro_image_conda_meta.txt"; binv = D + "hicpro/hicpro_image_bowtie2_version.txt"
    bt = g(binv, r"/HiC-Pro_v\d+\.\d+\.\d+/bin/bowtie2-align-s version (\d+(?:\.\d+)*)$")  # the Bowtie2 binary of the HiC-Pro image, which mapped the Hi-C reads
    A.fact(G, "the version printed by that binary equals the bowtie2 package of the image listing", bt == g(image, r"^bowtie2-(\d+(?:\.\d+)*)-"), binv + " + " + image)
    A.fact(G, "HiC-Pro mapped the Hi-C reads with the Bowtie2 of its own conda environment (same environment name as the image listing)", set(envs.values()) == {"HiC-Pro_v" + hp["HG002"]}, D + "hicpro/*/hicpro_output/logs/001/mapping_step1.log + " + image)
    hp = hp["HG002"]
    S1 = "scripts-and-logs: " + meta + ", " + tools + ", " + verfile
    A.log(f"versions: pore-c-py {pcp}, minimap2 {mm}, pairtools {pt}, samtools {sa}, cooler {co}, python {py}, numpy {npv}, pandas {pdv}, scipy {spv}, HiC-Pro {hp}, Bowtie2 of the HiC-Pro image {bt}")
    A.need(G, P, f"with pore-c-py {pcp}, minimap2 {mm} and pairtools {pt}, and Hi-C with HiC-Pro {hp}", S1 + ", " + D + "hicpro/HG002/hicpro_output/logs/001/build_raw_maps.log")
    A.need(G, P, f"and Bowtie2 {bt}, binning contacts", binv + " (bowtie2-align-s of the HiC-Pro image, the binary named in mapping_step1.log)")
    A.need(G, P, f"binning contacts with cooler {co} and samtools {sa} under Python {py} (numpy {npv}, pandas {pdv}, scipy {spv})", S1)

    # ---- HiC-Pro and pairtools settings, bin sizes, balancing
    cfg = lambda x, k: g(D + f"hicpro/{x}/config-hicpro.txt", rf"^{k} = (\d+)\s*$", int)
    mq, rm = cfg("HG002", "MIN_MAPQ"), cfg("HG002", "RM_MULTI")
    A.fact(G, "HG002 and CHM13 HiC-Pro configurations have the same MIN_MAPQ and RM_MULTI", (mq, rm) == (cfg("CHM13", "MIN_MAPQ"), cfg("CHM13", "RM_MULTI")), D + "hicpro/*/config-hicpro.txt")
    A.fact(G, "Bowtie2 ran in local mode (--local in BOWTIE2_GLOBAL_OPTIONS) in both HiC-Pro configurations", all(g(D + f"hicpro/{x}/config-hicpro.txt", r"^BOWTIE2_GLOBAL_OPTIONS = .*(--local) ") == "--local" for x in ("HG002", "CHM13")), D + "hicpro/*/config-hicpro.txt")
    A.need(G, P, f"(HiC-Pro \\textttMIN\\_MAPQ {mq}, \\textttRM\\_MULTI {rm}, Bowtie2 local mode)", D + "hicpro/HG002/config-hicpro.txt")
    pr = "scripts/hic/porec_mapq_rerun.sbatch"; mq1 = g(pr, r"parse2 default --min-mapq (\d+)\)", int); mq0 = g(pr, r'MQS="\d+ (\d+)"', int)
    cmp_ = SC + "rerun_cifi.compare.txt"; cmpp = SN + "rerun_porec.compare.txt"
    A.fact(G, "the CiFi and Pore-C reruns with the parse2 default (--min-mapq 1) reproduce the paper's matrices pixel by pixel", g(cmp_, r"differing pixels (\d+);", int) == 0 == g(cmpp, r"differing pixels (\d+);", int), cmp_ + " + " + cmpp)
    A.need(G, P, f"(its default \\texttt-min-mapq {mq1}), and we also rebuilt both with multi-mapping monomers kept (\\texttt-min-mapq {mq0})", pr)
    attrs = A.tsv(D + "hicpro/mcool_balance_attrs.tsv"); res = sorted({int(r["resolution_bp"]) for r in attrs})
    cfgres = sorted(int(x) // 1000 for x in g(D + "hicpro/HG002/config-hicpro.txt", r"^BIN_SIZE = ([\d ]+)$").split())
    A.fact(G, "the resolutions of the four mcool files equal the BIN_SIZE list of the HiC-Pro configuration", [x // 1000 for x in res] == cfgres, D + "hicpro/mcool_balance_attrs.tsv + config-hicpro.txt")
    kb = [x // 1000 for x in res]
    A.need(G, P, f"We generated contact matrices at {', '.join(map(str, kb[:-1]))} and {kb[-1]} kb resolution", D + "hicpro/mcool_balance_attrs.tsv")
    ig = {int(r["ignore_diags"]) for r in attrs}; A.fact(G, "all four matrices at all resolutions were balanced with one ignore_diags value", len(ig) == 1, D + "hicpro/mcool_balance_attrs.tsv"); ig = ig.pop()
    A.fact(G, "all four matrices were balanced genome-wide (cis_only False)", {r["cis_only"] for r in attrs} == {"False"}, D + "hicpro/mcool_balance_attrs.tsv")
    A.fact(G, "the cooler help says that ignore_diags 2 ignores the diagonals -1, 0, 1 (the main diagonal and one on each side)", g(D + "hicpro/cooler_balance_help.txt", rf"{ig} ignores diagonals \((-1, 0, 1)\)") == "-1, 0, 1", D + "hicpro/cooler_balance_help.txt")
    A.need(G, P, f"ignoring the main diagonal and the {A.WORD[2 * (ig - 1)]} next to it (\\texttt-ignore-diags {ig})", D + "hicpro/mcool_balance_attrs.tsv + " + D + "hicpro/cooler_balance_help.txt")

    # ---- pair counts from the final end sets
    def ends(gname):
        rows = [l.split("\t") for l in A.raw(D + f"final33/{gname}_phr.bed").splitlines()]
        return [(hap(r[0]), hap(r[3]), int(r[2]) - int(r[1])) for r in rows]
    hg, ch = ends("hg002"), ends("chm13")
    cnt = lambda e: (len(e), len({x[1] for x in e}), len(e) * (len(e) - 1) // 2, sum(a[0] == b[0] for a, b in itertools.combinations(e, 2)))
    (nh, ah, ph, sh), (nc, ac, pcc, sc) = cnt(hg), cnt(ch)
    A.fact(G, "the same-chromosome pairs of HG002 are the pairs of two copies of one arm and the p-q pairs of one chromosome", all(a[0] != b[0] or a[1] == b[1] or {a[1][-1], b[1][-1]} == {"p", "q"} for a, b in itertools.combinations(hg, 2)), D + "final33/hg002_phr.bed")
    src = D + "final33/hg002_phr.bed"
    def maxpairs(e):  # most PHR pairs that two arms on different chromosomes can contribute in one genome: copies of the first arm times copies of the second
        c = {}
        for x in e: c[x[1]] = c.get(x[1], 0) + 1
        return max(c[a_] * c[b_] for a_, b_ in itertools.combinations(c, 2) if a_.rsplit("_", 1)[0] != b_.rsplit("_", 1)[0])
    A.log(f"HG002 {nh} ends on {ah} arms, {ph} pairs, {sh} same chromosome; CHM13 {nc} ends on {ac} arms, {pcc} pairs, {sc} same chromosome; most pairs per arm pair {maxpairs(hg)} and {maxpairs(ch)}")
    A.need(G, P, f"because one genome gives at most {A.WORD[maxpairs(hg)]} PHR pairs per arm pair ({A.WORD[maxpairs(ch)]} in CHM13)", src + " + " + D + "final33/chm13_phr.bed")
    A.need(G, P, f"In HG002 the {nh} PHR sequences on {ah} arms give {ph:,} pairs ({nh} times {nh - 1}, halved), and removing the {sh} pairs on the same chromosome leaves the {ph - sh:,} pairs of Fig.", src)
    bw = A.tsv("scripts/hic/bw_mantel_pairsets.tsv"); bsrc = "scripts/hic/bw_mantel_pairsets.tsv"
    row = lambda run, st, pairs, part=None: [r for r in bw if r["run"] == run and r["statistic"] == st and r["pairs"] == pairs and (part is None or r["partition"] == part)]
    for rn in ("HG002_hic_50000", "flank_HG002_hic_50000", "CHM13_hic_50000", "flank_CHM13_hic_50000"):
        x = row(rn, "BW", "inter", "freq754"); A.fact(G, f"{rn}: B/W of the pair set 'inter' (freq754 partition) is one row", len(x) == 1, bsrc)
    pairsof = lambda rn: int(row(rn, "BW", "inter", "freq754")[0]["n_within"].split(".")[0]) + int(row(rn, "BW", "inter", "freq754")[0]["n_between"].split(".")[0])
    A.fact(G, "HG002: the end pairs of the final BED minus the same-chromosome pairs equal the pairs of the B/W table", (ph - sh, sh) == (pairsof("HG002_hic_50000"), int(float(row("HG002_hic_50000", "BW", "inter", "freq754")[0]["n_dropped_same_chrom"]))), bsrc + " + " + src)
    A.fact(G, "CHM13: the end pairs of the final BED minus the same-chromosome pairs equal the pairs of the B/W table", (pcc - sc, sc) == (pairsof("CHM13_hic_50000"), int(float(row("CHM13_hic_50000", "BW", "inter", "freq754")[0]["n_dropped_same_chrom"]))), bsrc + " + " + D + "final33/chm13_phr.bed")
    assign = A.tsv("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"); k = len({r["Community"] for r in assign})
    A.need(G, P, f"(in HG002 each haplotype copy of an arm counts separately: {ph - sh:,} pairs after removing the {sh} pairs of the same chromosome, that is the two copies of one arm and p with q, and {pcc - sc} pairs in CHM13) as within-community or between-community using the arm-level Leiden (k={k}) partition", src + " + " + D + "final33/chm13_phr.bed + data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")
    A.exempt(P, "B/W<1 indicates stronger within-community contact", CONV)
    PT = "scripts/hic/bw_community_permutation.tsv"; pt = A.tsv(PT); np_ = {int(r["n_perm"]) for r in pt}
    A.fact(G, "B/W permutation test: the same runs and B/W as the B/W table, one number of permutations, B/W below 1 and p below 0.001 in every run", len(np_) == 1 and {r["run"] for r in pt} == {r["run"] for r in bw} and all(abs(float(r["BW"]) - float(row(r["run"], "BW", "inter", "freq754")[0]["BW"])) < 1e-6 and float(r["BW"]) < 1 and float(r["p_BW"]) < 1e-3 for r in pt), PT)
    A.need(G, P, f"with a one-sided permutation test that shuffles the communities over the arms with community sizes fixed ({np_.pop():,} permutations), because pairs of arms share arms", PT)
    flank = {(int(r["flank_end"]) - int(r["flank_start"])) // 1000 for gn in ("hg002", "chm13") for r in A.tsv(D + f"final33/{gn}_null.domains.tsv")}
    A.fact(G, "every end of both genomes has one flank length", len(flank) == 1, D + "final33/*_null.domains.tsv"); fl = flank.pop()
    fk = g(SIMRUN, r"--flanking-kb (\d+)", int); A.fact(G, "the flank control ran with --flanking-kb equal to the flank of the simulation domains", fk == fl, SIMRUN + " + " + D + "final33/hg002_null.domains.tsv")
    A.need(G, P, f"on the {fl} kb immediately centromere-ward of each PHR, outside the called PHR and over the same arm-pair set", SIMRUN)
    bwv = lambda rn: float(row(rn, "BW", "inter", "freq754")[0]["BW"]); mrow = lambda rn: row(rn, "mantel", "inter")[0]
    cp = lambda rn: (f"{float(mrow(rn)['rho']):.3f}", int(float(mrow(rn)["n_pairs"])))
    kbp = lambda rn: int(rn.split("_")[-1]) // 1000
    A.need(G, P, f"In HG002 Hi-C at {kbp('HG002_hic_50000')} kb, B/W is {bwv('HG002_hic_50000'):.4f} for PHR windows and {bwv('flank_HG002_hic_50000'):.4f} for the flanks ({pairsof('HG002_hic_50000'):,} haplotype-copy pairs) while ρ is {cp('HG002_hic_50000')[0]} and {cp('flank_HG002_hic_50000')[0]} ({cp('HG002_hic_50000')[1]} arm pairs)", bsrc)
    A.need(G, P, f"In CHM13 Hi-C the same comparison gives {bwv('CHM13_hic_50000'):.4f} against {bwv('flank_CHM13_hic_50000'):.4f} and {cp('CHM13_hic_50000')[0]} against {cp('flank_CHM13_hic_50000')[0]} ({cp('CHM13_hic_50000')[1]} arm pairs)", bsrc)
    pb = "scripts/hic/human_pair_dependency_test.py"; boots = g(pb, r"PERMS, BOOTS, SEED = \d+, (\d+), \d+", int); sm = "scripts/hic/mouse_stage_profile_disambiguation.py"
    lo, hi = g(sm, r"np\.percentile\(rhos, \[([\d.]+), [\d.]+\]\)", float), g(sm, r"np\.percentile\(rhos, \[[\d.]+, ([\d.]+)\]\)", float)
    A.need(G, P, f"each of {boots:,} bootstrap replicates draws the arms with replacement and weights every pair by the product of the draw counts of its two arms", pb + " + " + sm)
    A.need(G, P, f"we report the {lo:g}th and {hi:g}th percentiles of the weighted correlation of the ranks of the observed pairs", sm)

    # ---- read-level simulation
    sl = lambda job, rx: g(LOG, rf"^{job}\.\d+\t" + rx)
    nh_, nc_ = int(sl("wsim_hg002", r"simulate: (\d+) ends")), int(sl("wsim_chm13", r"simulate: (\d+) ends"))
    wh, wc = int(sl("wsim_hg002", r"simulate: wrote (\d+) read pairs")), int(sl("wsim_chm13", r"simulate: wrote (\d+) read pairs"))
    ppk = float(sl("wsim_hg002", r"simulate: .*?, ([\d.]+) pairs per kb of end domain")); ppk13 = float(sl("wsim_chm13", r"simulate: .*?, ([\d.]+) pairs per kb of end domain"))
    dom = lambda gn: sum((int(r["phr_end"]) - int(r["phr_start"]) + int(r["flank_end"]) - int(r["flank_start"])) / 1000 for r in A.tsv(D + f"final33/{gn}_null.domains.tsv"))
    A.fact(G, "pairs written equal pairs per kb times the kb of the end domains (PHR window plus flank), both genomes", (wh, wc) == (round(ppk * dom("hg002")), round(ppk13 * dom("chm13"))) and ppk == ppk13, LOG + " + " + D + "final33/*_null.domains.tsv")
    A.fact(G, "the simulated end counts equal the BED rows", (nh_, nc_) == (nh, nc), LOG)
    models = set(re.findall(r"simulate: \d+ ends.*, error (from profiles|[\d.]+),", A.raw(LOG)))
    A.need(G, P, f"We ran {A.WORD[len(models)]} error models", LOG)
    A.fact(G, "CiFi has only the first error model (one CiFi simulation job in the final run, none with real-read profiles)", {l.split("\t")[0].rsplit(".", 1)[0] for l in A.raw(LOG).splitlines() if "cifi" in l.split("\t")[0]} == {"simcifi"}, LOG)
    smin, smax = int(sl("simhic", r"simulate: .*s in \[(\d+), \d+\]")), int(sl("simhic", r"simulate: .*s in \[\d+, (\d+)\]"))
    A.need(G, P, f"(the PHR window plus its {fl} kb centromere-ward flank)", D + "final33/*_null.domains.tsv")
    A.need(G, P, f"the second lay at a distance between {smin // 1000} and {smax // 1000} kb drawn with probability inversely proportional to the distance, toward the telomere or the centromere at random, at {ppk:g} read pairs per kb of end domain ({wh:,} pairs over {nh_} HG002 ends, {wc:,} over {nc_} CHM13 ends)", LOG)
    SP = "scripts/hic/sim_porec_null.py"
    mx, base = g(SP, r"min\((\d+), \d+ \+ int\(rng\.poisson", int), g(SP, r"min\(\d+, (\d+) \+ int\(rng\.poisson", int)
    A.fact(G, "the Poisson mean is the mean number of monomers minus the two fixed monomers, as in the code", g(SP, r"max\(0\.0, a\.mean_monomers - (\d+)\)", int) == base, SP)
    mean = float(sl("simporec", r"simulate: .*mean monomers ([\d.]+)")); rk = float(sl("simporec", r"simulate: .*?([\d.]+) reads per kb"))
    A.need(G, P, f"each read held {A.WORD[base]} monomers plus a Poisson number with mean {mean - base:g} (at most {mx} monomers), each the NlaIII or DpnII restriction fragment at a position drawn in the same way, joined by the restriction site, at {rk:g} reads per kb of end domain", LOG + " + " + SP)
    er = lambda job, w: float(sl(job, rf"simulate: .*errors .*{w} ([\d.]+)"))
    rlh, rlc = int(sl("simhic", r"simulate: .*read length (\d+),")), int(sl("simhic13b", r"simulate: .*read length (\d+),"))
    eh, ec = float(sl("simhic", r"simulate: .*, error ([\d.]+),")), float(sl("simhic13b", r"simulate: .*, error ([\d.]+),"))
    A.fact(G, "the first model has one Hi-C substitution rate in both genomes", eh == ec, LOG)
    sub, ins, dele = (er("simporec", w) for w in ("sub", "ins", "del")); ci = [er("simcifi", w) for w in ("sub", "ins", "del")]; ratio = {round(a / b) for a, b in zip((sub, ins, dele), ci)}
    A.fact(G, "the CiFi rates are one tenth of the Pore-C rates for substitutions, insertions and deletions", ratio == {10}, LOG)
    pr_ = lambda x: f"{round(100 * x, 6):g}%"
    A.need(G, P, f"In the first, Hi-C reads ({rlh} bp in HG002, {rlc} bp in CHM13, as the real reads) carried {pr_(eh)} substitutions, Pore-C reads {pr_(sub)} substitutions, {pr_(ins)} insertions and {pr_(dele)} deletions, and CiFi reads one {A.WORD[ratio.pop()]}th of these rates", LOG)
    A.exempt(P, "over its 5' soft clip", CONV); A.exempt(P, "over its 3' soft clip", CONV)  # 5' and 3' ends of a read
    ev = {k_: g(D + f"logs/wprof_{k_}.every.txt", rf"assay {a}; sample {s}; every (\d+)th read", int) for k_, a, s in (("hg002.2889801", "hic", "HG002"), ("chm13.2889806", "hic", "CHM13"), ("porec.2889812", "porec", "HG002"))}
    eh_, ec_, ep_ = ev["hg002.2889801"], ev["chm13.2889806"], ev["porec.2889812"]
    A.need(G, P, f"(every {eh_:,}th Hi-C read in HG002, every {ec_:,}th in CHM13, every {ep_:,}th Pore-C read)", D + "logs/wprof_*.every.txt")
    # error rates and MAPQ pass fractions: mate 1 of HG002, simulation (second model) against the sampled real reads
    MATE = 1
    simr = [r for r in A.tsv(SC + f"errrate/errrate6_hg002_m{MATE}.rates.tsv") if r["set"] == "sim" and r["min_mapq"] == "0"]; real = [r for r in A.tsv(SN + "realistic/hg002_hic_whole.real_rates.tsv") if r["mate"] == str(MATE) and r["min_mapq"] == "0"]
    A.fact(G, "one simulated and one real row for mate 1 of HG002 at min_mapq 0", len(simr) == len(real) == 1, SC + "errrate/errrate6_hg002_m1.rates.tsv + " + SN + "realistic/hg002_hic_whole.real_rates.tsv")
    rb = lambda p: {int(r["min_mapq"]): int(r["pairs"]) for r in A.tsv(p)}; sim_p = rb(SN + "realistic/null_wprof_pk40.rates_by_mapq.tsv")
    mc = A.raw(SC + "mapq_filter_counts.txt").splitlines()[0]; tot = int(re.search(r"total (\d+)", mc).group(1)); kept = {int(a): int(b) for a, b in re.findall(r"MAPQ >= (\d+) on both reads (\d+)", mc)}
    T1, T2 = sorted(kept)
    A.fact(G, "the first line of mapq_filter_counts.txt is the HG002 log (sc_collect.sbatch writes mapqHG002 before mapqCHM13)", bool(re.search(r"mapqHG002\.\d+\.log \$Q/logs/mapqCHM13", A.raw("scripts/hic/sc_collect.sbatch"))), "scripts/hic/sc_collect.sbatch")
    A.fact(G, "the MAPQ thresholds of the simulation tables equal those of the real-read counts", sorted(sim_p)[1:] == [T1, T2], SC + "mapq_filter_counts.txt + " + SN + "realistic/null_wprof_pk40.rates_by_mapq.tsv")
    A.need(G, P, f"(HG002 Hi-C read {MATE}: {100 * float(simr[0]['mismatch_per_base']):.2f}% simulated, {100 * float(real[0]['mismatch_per_base']):.2f}% real) and in the fraction of pairs passing MAPQ \\geq{T1} and \\geq{T2} ({pc(sim_p[T1] / sim_p[0])} and {pc(sim_p[T2] / sim_p[0])} simulated, {pc(kept[T1] / tot)} and {pc(kept[T2] / tot)} real)", SC + "errrate/errrate6_hg002_m1.rates.tsv + " + SN + "realistic/ + " + SC + "mapq_filter_counts.txt")
    # bins of the simulation that keep their reads (unique bins), threshold TH
    TH = 0.05; ua = D + "uniqbins5/uniqbins.2955263.args.txt"
    A.fact(G, "the unique-bin runs of the final set used max_out and max_foreign equal to the threshold of the text", g(ua, rf"'max_out': ({TH}), 'max_foreign': {TH}", float) == TH, ua)
    mo, rs = g(ua, r"'min_origin': (\d+)", int), g(ua, r"'res': (\d+)", int)
    A.need(G, P, f"at {rs // 1000} kb, the bins that received at least {mo} simulated reads, whose simulated reads return to their own chromosome in at least {pc(1 - TH, 0)} of cases and that receive at most {pc(TH, 0)} of their reads from another chromosome", ua)
    reg = lambda f: A.tsv(D + f"uniqbins5/{f}.regions.tsv")
    def cover(rows):
        u, t = sum(int(r["unique_bp"]) for r in rows), sum(int(r["end"]) - int(r["start"]) for r in rows); return u, t, len({hap(r["arm"]) for r in rows if int(r["unique_bp"]) > 0})
    uh, th_, nah = cover(reg(f"hg002.t{TH}.HG002_HiC")); uc, tc, nac = cover(reg(f"chm13.t{TH}.CHM13_HiC"))
    A.fact(G, "the PHR sequence of the unique-bin regions equals that of the final BEDs", (th_, tc) == (sum(x[2] for x in hg), sum(x[2] for x in ch)), D + "uniqbins5/*.regions.tsv + final33/*_phr.bed")
    acro = ("chr13", "chr14", "chr15", "chr21", "chr22")
    keep_acro = [r["arm"] for f in (f"hg002.t{TH}.HG002_HiC", f"chm13.t{TH}.CHM13_HiC") for r in reg(f) if hap(r["arm"]).split("_")[0] in acro and hap(r["arm"]).endswith("_p") and int(r["unique_bp"]) > 0]
    A.fact(G, "no acrocentric short arm (13p, 14p, 15p, 21p, 22p) keeps a unique bin in HG002 or CHM13", not keep_acro, D + "uniqbins5/*.regions.tsv")
    A.log(f"unique bins at {TH}: HG002 {uh} of {th_} bp on {nah} arms, CHM13 {uc} of {tc} bp on {nac} arms; acrocentric p arms with a unique bin: {keep_acro}")
    A.need(G, P, f"These bins cover {pc(uh / th_)} of the PHR sequence in HG002 ({mb(uh)} of {mb(th_)} Mb, {nah} arms) and {pc(uc / tc)} in CHM13 ({mb(uc)} of {mb(tc)} Mb, {nac} arms), and no acrocentric short arm keeps one", D + "uniqbins5/*.regions.tsv")
    un = {(r["contact"]): r for r in A.tsv(D + f"uniqbins5/mantel.t{TH}.unique.tsv") if r["statistic"] == "mantel" and r["subset"] == "all"}
    al = {(r["contact"]): r for r in A.tsv(D + f"uniqbins5/mantel.t{TH}.allsame.tsv") if r["statistic"] == "mantel" and r["subset"] == "all"}
    f3 = lambda r: f"{float(r['rho']):.3f}"; usrc = D + f"uniqbins5/mantel.t{TH}.{{unique,allsame}}.tsv"
    A.fact(G, "the unique-bin Mantel tests of Hi-C use the same arms as the all-bin tests of the same arms", un["HG002_HiC"]["n_arms"] == al["HG002_HiC"]["n_arms"] and un["CHM13_HiC"]["n_arms"] == al["CHM13_HiC"]["n_arms"] and al["HG002_PoreC"]["n_arms"] == al["HG002_HiC"]["n_arms"], usrc)
    A.need(G, P, f"the arm-level Mantel ρ is {f3(un['HG002_HiC'])} in HG002 Hi-C ({un['HG002_HiC']['n_arms']} arms, {un['HG002_HiC']['n_pairs']} pairs, p = {pf(float(un['HG002_HiC']['p_perm']))}) against {f3(al['HG002_HiC'])} with all bins of the same arms, "
                 f"{f3(un['CHM13_HiC'])} in CHM13 Hi-C ({un['CHM13_HiC']['n_arms']} arms, {un['CHM13_HiC']['n_pairs']} pairs, p = {pf(float(un['CHM13_HiC']['p_perm']))}) against {f3(al['CHM13_HiC'])}, "
                 f"and {f3(un['HG002_PoreC'])} in HG002 Pore-C ({un['HG002_PoreC']['n_arms']} arms with contacts, {un['HG002_PoreC']['n_pairs']} pairs, p = {pf(float(un['HG002_PoreC']['p_perm']))}) against {f3(al['HG002_PoreC'])} with all bins of the {al['HG002_PoreC']['n_arms']} HG002 arms", usrc)
    A.need(G, P, f"CiFi keeps contacts on {un['HG002_CiFi']['n_arms']} arms, too few for a test", usrc)

    # ---- depth calibration
    cal = "scripts/hic/calibrate_artefact.py"; r5 = g(cal, r'"--resolution", type=int, default=(\d+)', int)
    A.fact(G, "no calibration call of the chain passes --resolution (the default of calibrate_artefact.py applies)", all("--resolution" not in l for f in ("scripts/hic/calibrate_runs.sh", "scripts/hic/calibrate_runs_mapq1.sh", "scripts/hic/hic_sim_followup.sh") for l in A.raw(f).splitlines() if "calibrate_artefact.py" in l), "scripts/hic/calibrate_runs.sh, calibrate_runs_mapq1.sh, hic_sim_followup.sh")
    A.need(G, P, f"the ratio of real to simulated raw cis contacts inside its PHR window at {r5 // 1000} kb", cal)
    cs = "scripts/hic/corrected_res_stats.sbatch"; cres = [int(x) // 1000 for x in g(cs, r"^for r in ([\d ]+); do").split()]; sr = g(cs, r"--scale-resolution (\d+)", int)
    A.fact(G, "the subtraction used the scale factors of the 5 kb calibration (--scale-resolution equals the default of calibrate_artefact.py)", sr == r5, cs + " + " + cal)
    A.need(G, P, f"at the resolution of each statistic ({cres[0]} and {cres[1]} kb)", cs)

    # ---- Hi-C with uniquely mapped reads
    th = sorted(int(r["min_mapq"]) for r in A.tsv(SN + "realistic/null_wprof_pk40.rates_by_mapq.tsv")); other = lambda p: {int(r["min_mapq"]): int(r["in_phr_of_another_arm"]) for r in A.tsv(p)}
    rate = lambda p: {int(r["min_mapq"]): int(r["in_phr_of_another_arm"]) / int(r["reads"]) for r in A.tsv(p)}; rts = [rate(SN + f) for f in ("hg002_null_pk40.rates_by_mapq.tsv", "realistic/null_wprof_pk40.rates_by_mapq.tsv", "realistic/chm13_null_wprof_pk40.rates_by_mapq.tsv")]
    kept, unf = [100 * r[th[2]] for r in rts], [100 * r[th[0]] for r in rts]
    A.fact(G, "the simulation tables have the thresholds 0, 1 and 2, and the rate of the table is reads in the PHR of another arm over reads", th == [0, 1, 2] and all(abs(float(r["rate_another_arm"]) - int(r["in_phr_of_another_arm"]) / int(r["reads"])) < 1e-6 for f in ("hg002_null_pk40.rates_by_mapq.tsv", "realistic/null_wprof_pk40.rates_by_mapq.tsv", "realistic/chm13_null_wprof_pk40.rates_by_mapq.tsv") for r in A.tsv(SN + f)), SN + "*rates_by_mapq.tsv")
    for doc_, pct_, ge_ in ((P, "%", "\\geq"), (L, "%", "≥ ")):
        A.need(G, doc_, f"In our simulation of misplaced reads, {min(kept):.2f}{pct_} to {max(kept):.1f}{pct_} of the reads kept at MAPQ {ge_}{th[2]} lie in the PHR of another arm, against {min(unf):.1f}{pct_} to {max(unf):.1f}{pct_} without the filter", SN + "*rates_by_mapq.tsv")
    wl = lambda gn, v: g(SN + f"rebalance/{gn}_mapq2_{v}.weights.log", r"^50000 bp rebalanced: .*PHR windows with at least one weighted bin (\d+ of \d+)")
    mm0 = g(SIMRUN, r'madmax0\) BA="--mad-max (\d+)"', int)
    d_, m_ = wl("chm13", "default").split(" of "), wl("chm13", "madmax0").split(" of ")
    A.fact(G, "HG002 at MAPQ >= 2: every PHR window keeps a weighted bin at default and at --mad-max 0 balancing", wl("hg002", "default") == wl("hg002", "madmax0") and len(set(wl("hg002", "default").split(" of "))) == 1, SN + "rebalance/hg002_mapq2_*.weights.log")
    A.need(G, P, f"which in CHM13 at MAPQ \\geq{th[2]} removed the bins of {d_[0]} of {d_[1]} PHR windows, we balanced the CHM13 matrices with \\texttt-mad-max {mm0}, which kept all {m_[0]}", SN + "rebalance/chm13_mapq2_*.weights.log + " + SIMRUN)
    A.fact(G, "with --mad-max 0 every CHM13 PHR window keeps a weighted bin", m_[0] == m_[1] == d_[1], SN + "rebalance/chm13_mapq2_madmax0.weights.log")

    # ---- letter, Referee #3 Major point 3
    mis = {}
    for r in A.tsv(SN + "hg002_null_pk40.misassign.tsv"):
        if hap(r["end_a"]) != hap(r["end_b"]): mis[frozenset((r["end_a"], r["end_b"]))] = mis.get(frozenset((r["end_a"], r["end_b"])), 0) + float(r["rate"]) / 2
    bed = {(l.split("\t")[0], int(l.split("\t")[1])): l.split("\t")[3] for l in A.raw(D + "final33/hg002_phr.bed").splitlines()}
    def end(s):  # HG002#1#chr10:2204-72204_chr10_parm -> chr10_PATERNAL_q (haplotype 1 = PATERNAL, checked against the BED coordinates)
        h, rest = s.split("#")[1], s.split("#")[2]; c, rng = rest.split("_")[0].split(":"); k_ = (f"{c}_{'PATERNAL' if h == '1' else 'MATERNAL'}", int(rng.split("-")[0]))
        if k_ not in bed: raise SystemExit(f"{s} has no PHR region in final33/hg002_phr.bed")
        return bed[k_]
    seq = A.tsv("data/final33/human_HG002_porec_20000bp_seqlevel.tsv")
    X = [(mis.get(frozenset((end(r["seq_a"]), end(r["seq_b"]))), 0.0), float(r["jaccard"])) for r in seq]
    rho = spearmanr([x[0] for x in X], [x[1] for x in X])[0]
    cal_ = {r["measure"]: float(r["value"]) for r in A.tsv(SN + "calib/hg002_hic_wprof.summary.tsv")}
    csrc = SN + "hg002_null_pk40.misassign.tsv + data/final33/human_HG002_porec_20000bp_seqlevel.tsv + " + D + "final33/hg002_phr.bed"
    A.fact(G, "the seqlevel table has one row per HG002 end pair of the final set (different chromosomes)", len(X) == ph - sh == int(cal_["end_pairs"]), csrc + " + " + SN + "calib/hg002_hic_wprof.summary.tsv")
    A.log(f"placement-rate versus Jaccard: {len(X)} HG002 end pairs, {sum(x[0] > 0 for x in X)} with a nonzero rate, Spearman rho {rho:.4f}; calibration upper bound {cal_['expected_hi_over_observed']:.4f}")
    A.need(G, L, f"Misplaced Hi-C reads follow the sequence similarity of the two PHRs (ρ = {rho:.3f} over {len(X):,} pairs), and placement errors explain up to {pc(cal_['expected_hi_over_observed'])} of the contacts between PHRs in HG002 Hi-C", csrc + " + " + SN + "calib/hg002_hic_wprof.summary.tsv")
    nperm = g("scripts/hic/contact_stats.sbatch", r"--n-permutations (\d+)", int); e10 = round(math.log10(nperm))
    A.fact(G, "the permutation count is a power of ten", 10 ** e10 == nperm, "scripts/hic/contact_stats.sbatch")
    cr = lambda n, r_: {x["test"]: x for x in A.tsv(SN + f"corrected_res/{n}.{r_}.global_test.tsv")}["mantel"]
    assays = ("hg002_hic_wprof", "chm13_hic_wprof", "hg002_porec_wprof", "hg002_cifi")
    A.fact(G, "after subtraction of the upper bound the arm-level Mantel p of every assay (Hi-C HG002, Hi-C CHM13, Pore-C, CiFi) at 50 and 20 kb is 0 of the permutations", all(float(cr(a, r_)["p_value"]) == 0 for a in assays for r_ in (x * 1000 for x in cres)), SN + "corrected_res/*.global_test.tsv")
    rbm = lambda gn: float({x["test"]: x for x in A.tsv(SN + f"rebalance/{gn}_mapq2_madmax0.50000.global_test.tsv")}["mantel"]["U_statistic"])
    A.fact(G, "the Mantel p of both rebalanced MAPQ >= 2 matrices is 0 of the permutations", all(float({x["test"]: x for x in A.tsv(SN + f"rebalance/{gn}_mapq2_madmax0.50000.global_test.tsv")}["mantel"]["p_value"]) == 0 for gn in ("hg002", "chm13")), SN + "rebalance/*_madmax0.50000.global_test.tsv")
    A.need(G, L, f"After we subtract the upper bound of the expected errors, the arm-level Mantel ρ stays significant in every assay (p < {A.lit("10", CONV)}^-{e10}), and with Hi-C pairs of MAPQ ≥ {T2} on both reads it is {rbm('hg002'):.3f} in HG002 and {rbm('chm13'):.3f} in CHM13 at {rs // 1000} kb", SN + "corrected_res/*.global_test.tsv + " + SN + "rebalance/*_madmax0.50000.global_test.tsv")
    ac = "paper_prep/_brainstorming/final33_contact/armcov/armcov_rep.inter"; at = A.tsv(ac + ".tsv")
    ar = lambda c, s_: [r for r in at if r["contact"] == c and r["statistic"] == s_ and r["subset"] == "all"][0]
    DS = ("CHM13_HiC", "HG002_HiC", "HG002_PoreC", "HG002_CiFi"); np_ = {c: int(ar(c, "partial")["n_pairs"]) for c in DS}
    A.fact(G, "the three HG002 datasets share one pair set", len({np_[c] for c in DS[1:]}) == 1, ac + ".tsv")
    A.need(G, L, f"over the {np_['HG002_HiC']} pairs of arms on different chromosomes in each HG002 dataset and {np_['CHM13_HiC']} in CHM13 Hi-C, we controlled simultaneously", ac + ".tsv")
    pall = {float(r["p_perm"]) for r in at}; ap = g("scripts/hic/armcov_partial.sbatch", r"--perm (\d+) \$X --arm-cov \$V2", int)
    A.fact(G, "every Mantel and partial Mantel p of the controlled tests is 1/(permutations + 1), below 10^-4", pall == {round(1 / (ap + 1), 4)} and ap == nperm, ac + ".tsv + scripts/hic/armcov_partial.sbatch")
    fr = lambda c: f"{float(ar(c, 'mantel')['rho']):.3f} to {float(ar(c, 'partial')['rho']):.3f}"
    A.need(G, L, f"The correlation falls from {fr('CHM13_HiC')} in CHM13 Hi-C, from {fr('HG002_HiC')} in HG002 Hi-C, from {fr('HG002_PoreC')} in HG002 Pore-C and from {fr('HG002_CiFi')} in HG002 CiFi, and it stays significant throughout (p < {A.lit("10", CONV)}^-{e10})", ac + ".tsv")
    # contact propensity: the Spearman of the pair sum of log10 arm contact with the arm-pair contact, recomputed unrounded from the final arm-level matrices (logic of scripts/hic/contact_controls_r3m3.py --inter)
    def propensity(path):
        rows = [l.split("\t") for l in A.raw(path).splitlines()]; lab = rows[0][1:]; M = np.array([[float(v) for v in r[1:]] for r in rows[1:]]); M = (M + M.T) / 2
        arm = [re.sub(r"_(MATERNAL|PATERNAL)_", "_", x) for x in lab]; u = sorted(set(arm), key=arm.index); C = np.zeros((len(u), len(u)))
        for i, x in enumerate(u):
            for j, y in enumerate(u):
                if i != j: C[i, j] = np.mean([M[p_, q_] for p_ in range(len(arm)) if arm[p_] == x for q_ in range(len(arm)) if arm[q_] == y and p_ != q_])
        r = C.sum(1) - np.diag(C); k_ = [i for i in range(len(u)) if r[i] > 0]; u = [u[i] for i in k_]; C = C[np.ix_(k_, k_)]; r = C.sum(1) - np.diag(C)
        ch_ = [x.rsplit("_", 1)[0] for x in u]; I, J = np.triu_indices(len(u), k=1); sel = np.array([ch_[i] != ch_[j] for i, j in zip(I, J)]); I, J = I[sel], J[sel]; lr = np.log10(r)
        return float(np.corrcoef(rankdata(lr[I] + lr[J]), rankdata(C[I, J]))[0, 1]), len(u), len(I)
    MT = D + "final33/contact_matrices/"
    pm = {"CHM13_HiC": propensity(MT + "chm13_contact_matrix.tsv"), "HG002_HiC": propensity(MT + "hg002_contact_matrix.tsv.xz"), "HG002_PoreC": propensity(MT + "hg002_porec_contact_matrix.tsv"), "HG002_CiFi": propensity(MT + "hg002_cifi_contact_matrix.tsv")}
    A.log("contact propensity rank correlation with contact (recomputed, arms, pairs): " + "; ".join(f"{c} {pm[c][0]:.5f} {pm[c][1]} {pm[c][2]}" for c in pm))
    cov, cur = {}, None
    for l in A.raw(ac + ".txt").splitlines():
        m = re.match(r"^(\w+)\tmantel\tall arms", l)
        if m: cur = m.group(1); cov[cur] = {}
        m = re.match(r"^\s+covariate (.+?): rho with contact (-?[\d.]+), with similarity", l)
        if m: cov[cur][m.group(1)] = float(m.group(2))
    cp_ = {c: pm[c][0] for c in DS}
    A.fact(G, "the recomputed contact propensity correlations equal the table of the controlled tests to three decimals, on the same arms and pairs", all(round(pm[c][0], 3) == cov[c]["log contact propensity"] and pm[c][1:] == (int(ar(c, "partial")["n_arms"]), np_[c]) for c in DS), ac + ".txt + " + MT)
    A.fact(G, "in every dataset contact propensity has the largest absolute rank correlation with contact among the covariates", all(max(cov[c], key=lambda k_: abs(cov[c][k_])) == "log contact propensity" for c in DS), ac + ".txt")
    CC = "scripts/hic/contact_controls_r3m3.py"; blk = A.raw(CC).split("Pair covariates:\n")[1].split("Statistics")[0]; ngrp = sum(l.startswith("  ") and not l.startswith("   ") for l in blk.splitlines())
    armc = {m for m in re.findall(r"arm covariates (\[.*?\]) added", A.raw(ac + ".txt"))}; A.fact(G, "every dataset adds the same arm covariates (compartment, Alu and L1 content) to the covariate groups of the script", len(armc) == 1 and ngrp > 0, ac + ".txt + " + CC)
    ncov = ngrp + len(re.findall(r"'\w+'", next(iter(armc)))); A.need(G, L, f"controlled the contact association for {A.WORD[ncov]} covariates in a partial Mantel test", ac + ".txt + " + CC)
    for d_, ph_ in ((A.PAPER, "whose two ends come from the same chromosome end, so that every contact between two ends is a mapping error"), (L, "whose two ends come from the same end, so that every contact between two ends is a mapping error"),
                    (A.PAPER, "by the length of the PHR regions of the two arms"), (A.PAPER, "as the absolute difference between the two arms"), (A.PAPER, "spanning the two PHR windows"),
                    (A.PAPER, "the two HG002 copies of an end share the arm and are drawn together"), (A.PAPER, "for two arms we summed the contacts between each pair of their regions"), (A.PAPER, "the summed length of the regions of the two arms"),
                    (A.PAPER, "the smaller and the larger of the two ends' factors as lower and upper bounds")): A.exempt(d_, ph_, A.EXEMPT[4])  # a pair has two ends or arms, a diploid genome two copies of an end
    # ---- dependence of normalized contact on the number of valid bin-pairs (hic_bins), and the similarity correlation within quartiles of it
    BQ = {f"human {k}": f"data/final33/human_{k}_20000bp_seqlevel.tsv" for k in ("CHM13_hic", "HG002_hic", "HG002_porec", "HG002_cifi")}
    BQ.update({f"mouse {s_}": f"data/mouse_{s_}_phr_20000bp_seqlevel.tsv" for s_ in ("leptotene", "zygotene", "pachytene", "diplotene")})
    bq = {}
    for k, path in BQ.items():
        t = [r for r in A.tsv(path) if r["chr_a"] != r["chr_b"] and r["hic_contact_norm"] != ""]
        c, b, j = (np.array([float(r[x]) for r in t]) for x in ("hic_contact_norm", "hic_bins", "jaccard"))
        qs = np.array_split(np.argsort(b, kind="stable"), 4)  # quartiles of bin-pair count, ties kept in file order
        bq[k] = (spearmanr(c, b)[0], spearmanr(c, j)[0], sum(len(q) * spearmanr(c[q], j[q])[0] for q in qs) / len(c), len(t))
    A.log("normalized contact vs valid bin-pairs (rho bins, rho similarity, quartile-weighted rho similarity, pairs): " + "; ".join(f"{k} {v[0]:+.3f} {v[1]:.3f} {v[2]:.3f} {v[3]}" for k, v in bq.items()))
    hu, mo = [v for k, v in bq.items() if k.startswith("human")], [v for k, v in bq.items() if k.startswith("mouse")]
    sg = lambda x: f"{x:+.2f}"
    kbq, = {int(re.search(r"_(\d+)bp_", x).group(1)) // 1000 for x in BQ.values()}  # bin size of all eight tables, from their file names
    A.need(G, P, f"contact still correlates with the number of valid bin-pairs (Spearman ρ = {sg(min(v[0] for v in hu))} to {sg(max(v[0] for v in hu))} in human and {sg(min(v[0] for v in mo))} to {sg(max(v[0] for v in mo))} in mouse at {kbq} kb)", " + ".join(BQ.values()))
    A.need(G, P, f"which changes it by at most {math.ceil(max(abs(v[2] - v[1]) for v in hu) * 100) / 100:.2f} in human and gives ρ = {min(v[2] for v in mo):.2f} to {max(v[2] for v in mo):.2f} over the {A.WORD[len(mo)]} mouse stages", " + ".join(BQ.values()))
    A.need(G, L, f"Contact propensity is the strongest of these covariates (rank correlation with contact {min(cp_.values()):+.2f} to {max(cp_.values()):+.2f})", ac + ".txt")
    # ---- Statistics and reproducibility paragraph: sidedness and P value formula as written in each script
    for what, f_, rx in (("end profiles: one-sided circular shifts, 1 + count", "scripts/ci/end_profile_crosscorr.py", r"\(1 \+ sum\(v is not None and v >= r for v in null\)\) / n"),
                         ("human Mantel: one-sided, arms permuted, 1 + count", "scripts/hic/bw_mantel_pairsets.py", r"\(1 \+ \(null >= rho\)\.sum\(\)\) / \(1 \+ nperm\)"),
                         ("partial Mantel: one-sided, arms permuted, 1 + count", "scripts/hic/contact_controls_r3m3.py", r"\(1 \+ \(null\[:, k\] >= obs\[k\]\)\.sum\(\)\) / \(1 \+ a\.perm\)"),
                         ("mouse pairs: one-sided, 1 + count", "scripts/hic/mouse_stage_profile_disambiguation.py", r"cnt \+= r >= obs\n    return dict\(rho=obs, p_perm=\(cnt \+ 1\) / \(perms \+ 1\)"),
                         ("module order and repertoire: two-sided around the permutation mean, arms permuted, 1 + count", "scripts/cladistics/arm_module_arm_permutation.py", r"p2 = \(1 \+ \(abs\(T\[:, q\] - m\[q\]\) >= abs\(o\[q\] - m\[q\]\) - e\)\.sum\(\)\) / \(N \+ 1\)"),
                         ("arm types: count over permutations", "scripts/cladistics/peerq3_arm_type_asymmetry.py", r"pPQ = sum\(1 for g in gperm if g\[2\] <= tot\[3\]\) / n"),
                         ("B/W: one-sided, communities permuted over arms, 1 + count", "scripts/hic/bw_community_permutation.py", r"p_BW=\(1 \+ hb\) / \(1 \+ n\)"),
                         ("tip genes: two-sided", "scripts/ci/telomere_profile_arms.py", r'mannwhitneyu\(x, y, alternative="two-sided"\)'),
                         ("Fisher: simulated tables", "scripts/popgen/fst_from_affinity.py", r"fisher\.test\(m, simulate\.p\.value = TRUE")):
        A.fact(G, f"P value rule in the code, {what}", re.search(rx, (A.ROOT / f_).read_text()) is not None, f_)
    for ph_ in ("The Fisher exact tests on 2×5 tables have no direction", "Permutation p values that we computed are (1 + the number of permutations at least as extreme as the observed value) / (1 + the number of permutations)"): A.exempt(P, ph_, A.EXEMPT[4])
    A.need(G, L, f"we permute arm labels, rows and columns together ({ap:,} permutations)", "scripts/hic/armcov_partial.sbatch")
