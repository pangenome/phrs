"""Audit group mouse_discussion: the mouse sentences of Results ("Subtelomere similarity mirrors physical proximity") and of Methods
("Mouse pipeline"), the Discussion, and the letter points Referee #1 major points 6 and 7 and Referee #3 major point 5.
Sources (final set, all read from files of this repository, see data/audit_sources/mouse_discussion/MANIFEST.tsv):
  mouse per-pair correlations  data/mouse_<stage>_phr_20000bp_seqlevel.tsv (recomputed here) and scripts/hic/mouse_stage_profile_disambiguation.json (10,000 permutations and bootstraps)
  mouse satellite              mouse_sat_per_flank.tsv, mouse_{unmasked,satmasked}_phr.fa.fai, mouse_repeatmasker_head.txt, scripts/mouse/satmask/*.tsv
  human per-pair intervals     paper_prep/_brainstorming/final33_contact/pair_dependency/human_pair_dependency.tsv (written by scripts/hic/human_pair_dependency_test.py)
  communities and flanks       keep18794.final33.txt.xz, arm-leiden.seeds.final33.tsv.xz, mash_arm_leiden_communities.tsv, scripts/cladistics/peerq3_arm_type_asymmetry.py
  divergence and telomeres     divergence_summary.final33.tsv, telomere_end_curves.final33.compact.tsv.xz (make_mouse_discussion_sources.py), final33_tiers.final.tsv, final33_telomere_length_by_end.*"""
import json, math, re, statistics as st, subprocess, sys, tempfile
from collections import Counter
from scipy.stats import spearmanr

G, DS = "mouse_discussion", "data/audit_sources/mouse_discussion/"
STAGES = ("leptotene", "zygotene", "pachytene", "diplotene"); RES = 20000  # contact resolution (bp) of the main-text mouse analysis
EXCLUDE = ("C7", "C14", "C15", "C6")  # communities dropped in the arm-type test of Referee #1 major point 7: C7 acrocentric, C14 and C15 pseudoautosomal, C6
BINS = ((6, 10), (200, 500))  # kb distance windows of the telomere-end ratio: just outside the excluded 6 kb zone, and the far interior
ACRO = {f"chr{c}_p" for c in (13, 14, 15, 21, 22)}  # acrocentric short arms
NAME = re.compile(r"_(chr[0-9XY]+)_(p|q)arm$")


def run(A):
    P, L = A.PAPER, A.LETTER
    need = A.need
    CONV, SAMPLE, CITED = A.EXEMPT[4], A.EXEMPT[3], A.EXEMPT[5]
    ordn = lambda k: A.ORD[k] if k in A.ORD else f"{k}{'th' if 10 <= k % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(k % 10, 'th')}"
    sci1 = lambda p: f"{p / 10 ** math.floor(math.log10(p)):.1f}×10^{math.floor(math.log10(p))}"  # 1.49985e-3 -> 1.5×10^-3
    pw = lambda p: f"10^{round(math.log10(p))}"  # bound as a power of ten

    # ---- Referee #1 major point 7: arm type without C7, C6 and the pseudoautosomal communities; C6 bootstrap; mash; Leiden seeds ---------
    S = "scripts/cladistics/peerq3_arm_type_asymmetry.py"; asg = A.tsv("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")
    A.fact(G, "the two pseudoautosomal communities hold only chrX and chrY arms", all(r["ChromArm"].startswith(("chrX", "chrY")) for r in asg if r["Community"] in ("C14", "C15")) and {r["Community"] for r in asg if r["ChromArm"].startswith(("chrX", "chrY"))} == {"C14", "C15"}, "data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")
    with tempfile.TemporaryDirectory() as t:
        out = subprocess.run([sys.executable, str(A.ROOT / S), "--exclude", ",".join(EXCLUDE), "--out", f"{t}/t.tsv"], capture_output=True, text=True, check=True).stdout
    g = lambda rx: re.search(rx, out).groups(); w, wt, a, at = map(int, g(r"within communities (\d+) of (\d+) \([\d.]+\); all arm pairs (\d+) of (\d+)")); nr, = g(r"arms: (\d+)"); pq = float(g(r"\(P-Q <= obs\): ([\d.]+)")[0]); A.log(f"source {S} --exclude {','.join(EXCLUDE)}: {w} of {wt}, {a} of {at}, {nr} arms, p {pq}")
    need(G, L, f"Without C7, C6 and the two pseudoautosomal communities, {w} of {wt} within-community pairs ({100 * w / wt:.0f}%) join arms of the same type, against {a} of {at} ({100 * a / at:.0f}%) among all pairs of the remaining {nr} arms (p = {pq:.2f})", S)
    nb = A.grab("scripts/cladistics/jaccard_boot/jacboot.2994585.log", r"replicates (\d+),", int)
    need(G, L, f"a bootstrap that resamples the PHRs of every arm {nb:,} times and rebuilds the arm-level matrix and trees", "scripts/cladistics/jaccard_boot/jacboot.2994585.log")
    ref = A.tsv("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"); canon = lambda g_: " | ".join(sorted("+".join(sorted(m)) for m in g_.values()))
    grp = {}
    for r in ref: grp.setdefault(r["Community"], []).append(r["ChromArm"])
    seeds = A.tsv(DS + "arm-leiden.seeds.final33.tsv.xz"); cnt = Counter(r["partition"] for r in seeds); (p1, n1), (p2, n2) = cnt.most_common(2)
    sil = lambda p: st.mean(float(r["final_silhouette"]) for r in seeds if r["partition"] == p); ssrc = DS + "arm-leiden.seeds.final33.tsv.xz"
    A.fact(G, "the most frequent partition of the seed scan is the one in the 754-seed assignment file", p1 == canon(grp), ssrc)
    g2 = {frozenset(x.split("+")) for x in p2.split(" | ")}; g1 = {frozenset(x.split("+")) for x in p1.split(" | ")}
    A.fact(G, "the second partition differs from the first only in the groups of C3 and C8: it joins their six arms apart from 15q and leaves 15q alone", g1 - g2 == {frozenset(grp["C3"]), frozenset(grp["C8"])} and g2 - g1 == {frozenset({"chr15_q"}), frozenset((set(grp["C3"]) | set(grp["C8"])) - {"chr15_q"})}, ssrc)
    need(G, L, f"community stability across {len(seeds):,} Leiden seeds on the final set", ssrc); need(G, L, f"the partition that comes out most often, in {n1} seeds", ssrc)
    need(G, L, f"The second partition, in {n2} seeds (mean silhouette {sil(p2):.3f} against {sil(p1):.3f})", ssrc)
    cp = subprocess.run([sys.executable, str(A.ROOT / "scripts/community_rerun/compare_partitions.py"), str(A.ROOT / "data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"), str(A.ROOT / DS / "mash_arm_leiden_communities.tsv"), "mash"], capture_output=True, text=True, check=True).stdout
    ka, kb, ari = re.search(r"communities A (\d+), B (\d+);.*ARI ([\d.]+);", cp).groups(); A.log(f"source mash arm communities versus 754-seed partition: {ka} and {kb} communities, ARI {ari}")
    need(G, L, f"Leiden gives {kb} arm-level communities against our {ka} (adjusted Rand index {float(ari):.2f})", DS + "mash_arm_leiden_communities.tsv")

    # ---- Discussion ------------------------------------------------------------------------------------------------------------------------
    keep = A.raw(DS + "keep18794.final33.txt.xz").split(); ksrc = DS + "keep18794.final33.txt.xz"; asm = {x.split("#")[0] + "#" + x.split("#")[1] for x in keep}
    arm_all = {NAME.search(x).group(1) + "_" + NAME.search(x).group(2) for x in keep}; n46 = sum(x.startswith("CHM13#") for x in keep)
    nwin = A.grab(DS + "final33_telomere_length_by_end.log", r"windows with one adjacent telomere interval: (\d+)", int)
    A.fact(G, "the 18,794 windows of the telomere run are the 18,794 flanks of the final list", nwin == len(keep) == len(set(keep)), ksrc)
    A.fact(G, "the 46 CHM13 flanks are the 46 CHM13 files that the orientation script reads", n46 == A.grab("scripts/cladistics/arm_module_orientation.py", r"so the (\d+) CHM13 files", int), "scripts/cladistics/arm_module_orientation.py")
    for ph in (f"Across {len(asm)} assemblies we find that high-identity sharing extends to {len(asg)} of {len(arm_all)} arms", f"the {len(asm)}-assembly HPRCv2 panel"): need(G, P, ph, ksrc + " + data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")
    o = A.tsv("scripts/cladistics/arm_module_orientation.final33.tsv"); gb = sum(int(x["total_bp"]) for x in o) / 1e9
    need(G, P, f"Across the {n46} CHM13 arm ends and {gb:.1f} Gb of inter-arm alignment", ksrc + " + scripts/cladistics/arm_module_orientation.final33.tsv")
    dv = {r["key"]: r["value"] for r in A.tsv(DS + "divergence_summary.final33.tsv")}; dsrc = DS + "divergence_summary.final33.tsv"
    MU = A.grab("scripts/ci/hprc_heterolog_divergence.py", r"^MU = ([\d.e-]+)", float); A.fact(G, "the substitution rate of the divergence script is the one stored with the final run", abs(MU - float(dv["mu"])) < 1e-12, dsrc)
    Rav = float(dv["paralog_inter_chrom.d_sub_median_record"]) / float(dv["allelic_between_indiv.d_sub_median_record"])
    cv = {}
    for r in A.tsv(DS + "telomere_end_curves.final33.compact.tsv.xz"): cv.setdefault(r["arm"], []).append((float(r["from_kb"]), float(r["to_kb"]), float(r["ratio"]) if r["ratio"] else None))
    Rw = lambda lo, hi: st.median(st.median(v) for v in ([x[2] for x in b if x[2] and x[0] >= lo and x[1] <= hi] for b in cv.values()) if v)  # median over arms of the per-arm median ratio inside the window
    R1, R3 = Rw(*BINS[0]), Rw(*BINS[1]); csrc = DS + "telomere_end_curves.final33.compact.tsv.xz"
    ti = {r["community"]: r for r in A.tsv(DS + "final33_tiers.final.tsv")}; tsrc2 = DS + "final33_tiers.final.tsv"
    A.fact(G, "C15 holds the X and Y p arms (PAR1) and C7 the acrocentric short arms", set(ti["C15"]["arms"].split(",")) == {"chrX_p", "chrY_p"} and set(ti["C7"]["arms"].split(",")) == ACRO, tsrc2)
    T = lambda d_pct: f"{round(float(d_pct) / 100 / (2 * MU), -3):,.0f}"  # coalescence time in generations from a divergence in percent
    need(G, P, f"copies on X and Y coalesce about {T(ti['C15']['member_allelic_pct'])} generations ago, as deep as two alleles there (allelic divergence {float(ti['C15']['member_allelic_pct']):.2f}%), and copies on different acrocentric short arms about {T(ti['C7']['member_allelic_pct'])} generations ago ({float(ti['C7']['member_allelic_pct']):.2f}%)", tsrc2 + " + " + dsrc)
    # one pool of alleles: is the most similar copy as often on another arm as expected from the numbers of flanks?
    SPF = "data/audit_sources/homogenization/single_pool.tsv"; SPY = "scripts/ci/single_pool/pool_scan.py"; SIM = "data/audit_sources/homogenization/two_locus_sim.tsv"; sp = {}
    for r in A.tsv(SPF): sp.setdefault(r["community"], []).append(r)
    A.fact(G, "the single-pool table holds every community of two or more arms, with all its arms", {c: {r["arm"] for r in v} for c, v in sp.items()} == {c: set(ti[c]["arms"].split(",")) for c in ti if len(ti[c]["arms"].split(",")) > 1}, SPF + " + " + tsrc2)
    share = {c: tuple(st.mean(float(r[k]) / int(r["flank_bins"]) for r in v) for k in ("nearest_other", "expected")) for c, v in sp.items()}; rest = [v for c, v in share.items() if c not in ("C7", "C14", "C15")]  # C14 = PAR2, C15 = PAR1
    BIN = A.grab(SPY, r"^com, .*; B, L = (\d+), \d+", int) // 1000; pc = lambda v: f"{100 * v:.1f}"
    need(G, P, f"in {BIN} kb windows the most similar copy lies on the other arm in {pc(share['C15'][0])}% of cases in PAR1 and on another arm in {pc(share['C7'][0])}% on the acrocentric short arms (means over the arms, with {pc(share['C15'][1])}% and {pc(share['C7'][1])}% expected if the arm made no difference), against at most {pc(max(v[0] for v in rest))}% in the {A.WORD[len(rest)]} other communities of {A.lit('two', CONV)} or more arms outside the pseudoautosomal regions ({pc(min(v[1] for v in rest))} to {pc(max(v[1] for v in rest))}% expected)", SPF)
    sim = A.tsv(SIM); A.fact(G, "in the two-locus simulation the depth within a locus stays within 1% of its value at every exchange rate, and the depth between loci falls to it", all(abs(float(r["same_locus"]) / 2 - 1) < .01 for r in sim) and [float(r["different_loci"]) for r in sim] == sorted((float(r["different_loci"]) for r in sim), reverse=True) and float(sim[-1]["different_loci"]) / float(sim[-1]["same_locus"]) < 1.01, SIM)
    need(G, P, f"In simulations, exchange between {A.lit('two', CONV)} loci lowers the depth between them towards the depth within each, which does not change", SIM)
    SM = A.grab("scripts/ci/single_pool/two_locus_sim.py", r"n=(\d+)", int); MA, MN = A.grab(SPY, r"ok = m \+ x >= (\d+)", int) // 1000, A.grab(SPY, r"s\.sum\(\) < (\d+)", int)
    need(G, P, f"For every flank and for every {BIN} kb bin from the telomere we compared the flank with every other flank of its community that had at least {MA} kb aligned in the bin (at least {A.WORD[MN]} flanks on the same arm and {A.WORD[MN]} on other arms)", SPY)
    need(G, P, f"{SM:,} pairs of copies at {A.lit('two', CONV)} loci of equal size that exchange copies at a scaled rate 4Nm from {sim[0]['4Nm']} to {sim[-1]['4Nm']}", SIM)
    res = [c for c in ti if ti[c]["tier"] == "residual"]; coh = max((c for c in ti if c not in res), key=lambda c: float(ti[c]["ratio"])); A.fact(G, "one residual pairing, and C6 is the least cohesive of the other communities", res == ["C4"] and coh == "C6" and len(ti["C4"]["arms"].split(",")) == 2, tsrc2)
    TB = "data/audit_sources/terra/telomere_profile_arm_pairs.both.tsv"; tb = next(r for r in A.tsv(TB) if r["paralogous_divergence_beyond_10kb"] == "all"); TCUT = A.grab("scripts/ci/telomere_profile_arm_pairs.py", r'\["0-(\d+)"\] if hi <= ', int)
    need(G, P, f"the average block's common ancestor is {Rav:.1f} times older than that of two alleles, the sequence beyond {TCUT} kb of the telomere {float(tb["ratio_median_beyond_10kb"]):.1f} times, the terminal {TCUT} kb {float(tb["ratio_median_within_10kb"]):.1f} times, and where mixing is complete R = {A.lit('1', CONV)}", dsrc + " + " + TB)
    tg = A.tsv("scripts/ci/terra_tip_tss.tsv"); tip = {r["arm"] for r in tg}; ddx = sum(r["gene"].startswith("DDX11L") for r in tg); tk = A.grab("scripts/ci/terra_tip_summary.py", r"0 <= d <= (\d+)", int) // 1000
    TG = "data/audit_sources/terra/telomere_profile_arms.tipgene.tsv"; tz = {r["zone_kb"].startswith("0-"): r for r in A.tsv(TG)}
    need(G, P, f"starting within {tk} kb of its telomere-proximal end in CHM13, most often a DDX11L pseudogene ({ddx} of {len(tg)} genes), is not associated with how homogenized that arm is (p = {float(tz[True]['mann_whitney_p']):.2f} within {TCUT} kb of the telomere and p = {float(tz[False]['mann_whitney_p']):.2f} beyond)", f"scripts/ci/terra_tip_tss.tsv + {TG}")
    tl = {r["arm"]: r for r in A.tsv(DS + "final33_telomere_length_by_end.tsv")}; tsrc3 = DS + "final33_telomere_length_by_end.tsv"
    kar = sorted((a for a in tl if a not in ACRO and not a.startswith(("chrX", "chrY"))), key=lambda a: int(tl[a]["median_telomere_bp"])); rank = {a: i + 1 for i, a in enumerate(kar)}
    txt = DS + "final33_telomere_length_by_end.txt"; A.fact(G, "the ranks recomputed from the table equal those printed by the telomere script", all(rank[a] == int(k) for a, k in re.findall(r"(chr\w+) (\d+)(?:,|$)", A.grab(txt, r"^(ranks among .*)$").split(": ")[1])), txt)
    rr = lambda arms_: [(int(tl[a]["median_telomere_bp"]), float(tl[a]["ratio"])) for a in arms_ if tl[a]["ratio"] != "NA"]
    sp39, sp48 = rr(kar), rr(tl); BT = "scripts/ci/telomere_length_community_bootstrap.txt"
    bn, bg, bnone, br, bl, blo, bhi, bB = re.search(r"^without acrocentric p, X and Y: (\d+) ends in (\d+) groups \((\d+) ends without a community\), Spearman rho ([-\d.]+), (\d+)% ([-\d.]+) to ([-\d.]+) \((\d+) replicates", (A.ROOT / BT).read_text(), re.M).groups(); blo, bhi = float(blo), float(bhi)
    r39 = A.grab(txt, r"without acrocentric p, X and Y: \d+ arms; .* = ([-\d.]+), permutation", float); r48 = A.grab(txt, r"all arms with a ratio: \d+ arms; .* = ([-\d.]+), permutation", float)  # printed by the script, which ranks the unrounded ratios
    c39, c48 = spearmanr(*zip(*sp39))[0], spearmanr(*zip(*sp48))[0]  # from the table, whose ratio column has two decimals
    A.fact(G, "the correlations recomputed from the two-decimal table agree with those printed by the telomere script to 0.005", abs(c39 - r39) < 0.005 and abs(c48 - r48) < 0.005 and len(sp39) == int(A.grab(txt, r"without acrocentric p, X and Y: (\d+) arms", str)), txt)
    lo4 = [rank["chr4_q"], rank["chr12_q"], rank["chr3_p"]]
    need(G, P, f"The telomere tracts assembled next to our {nwin:,} windows reproduce two of the three shortest ends of that study, 12p and 17p ranking {ordn(rank['chr12_p'])} and {ordn(rank['chr17_p'])} of {len(kar)} ends without the acrocentric short arms and the sex chromosomes and 20q {ordn(rank['chr20_q'])}, but not its longest, with 4q, 12q and 3p ranking {ordn(min(lo4))} to {ordn(max(lo4))}", tsrc3 + " + " + DS + "final33_telomere_length_by_end.log")
    need(G, P, f"(Spearman ρ = {r39:.2f} over {len(sp39)} such ends, {bl}% interval {blo:.2f} to {bhi:.2f} from a bootstrap over communities, and ρ = {r48:.2f} when the acrocentric and sex-chromosome ends are included)", tsrc3 + " + " + txt)
    A.fact(G, "no significant correlation: the bootstrap covers the same ends and correlation as the telomere script, and its interval includes 0", int(bn) == len(sp39) and abs(float(br) - r39) < 0.0006 and blo < 0 < bhi, BT)
    need(G, P, f"the {bl}% interval comes from resampling the communities with replacement ({int(bB):,} replicates), with each of the {A.WORD[int(bnone)]} ends without a community as its own group", BT)
    for ph in ("a 32-bp satellite interspersed with hyperexpanded segmental duplications sit at 42 and 80 of 96 chromosome tips", "remain associated after the bouquet stage in 32% of pachytene cells", "reached most terminal knobs within 0.165 million years", "Across 117 vertebrate genomes"): A.exempt(P, ph, CITED)
