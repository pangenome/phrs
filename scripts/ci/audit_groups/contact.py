"""Group contact: the human sequence-to-3D-contact relationship (paper Results "Subtelomere similarity mirrors physical proximity" without its mouse sentences,
Methods "Contact controls: partial Mantel and matched duplications", the legends of Fig. 3 and Extended Data Fig. 3, and the letter points Referee #1 major 4 and 5,
minor 7, Referee #3 major 4 and Referee #5 L193-195).

Final set: 18,794 flanks, 15,641 PHRs, call w500final33.f773342, 754-seed arm partition. Sources and the proof that each is the final one:
  data/final33/human_*_20000bp_seqlevel.tsv          per-pair tables of the final set (md5 equal to pggb_final33/cascade/seqlevel on the cluster, MANIFEST.tsv)
  paper_prep/_brainstorming/final33_contact/          pair_dependency (bootstrap intervals, reads data/final33), global_test and flank tables of the final run
  scripts/hic/bw_mantel_pairsets.tsv                  B/W and Mantel on named pair sets of 2026-12-17, the group checks that its Mantel of all pairs
                                                      equals the final33_contact tables to 1e-6 (a Mantel value changes with any change of the PHR set)
  data/audit_sources/contact/                         copies from octopus01 (make_contact_sources.sh, MANIFEST.tsv): simulation chain simhic_final33 (numbers_files), unique-bin
                                                      runs 2955263/2955264, partial Mantel armcov5, matched duplications matched_sd/final33 (HG002 rerun of 2026-12-18)
No expected value is typed here: every number is computed from a table or grabbed from the script or log that ran the analysis."""
import collections, csv, io, math, re
from decimal import Decimal, ROUND_HALF_UP
import numpy as np
from scipy.stats import rankdata, spearmanr

G = "contact"; S = "data/audit_sources/contact/"; FC = "paper_prep/_brainstorming/final33_contact/"
NS, NC = S + "numbers_files/sim_hic_null/", S + "numbers_files/similarity_contact_sources/"
RES20, RES50, RES10 = 20000, 50000, 10000  # resolutions (bp) that select the tables below
DS = {"HG002_porec": "HG002_PoreC", "HG002_hic": "HG002_HiC", "HG002_cifi": "HG002_CiFi", "CHM13_hic": "CHM13_HiC"}  # seqlevel name -> name in the other tables


def rd(x, nd, sg=""):  # round half up of the decimal text of x
    return format(Decimal(str(x)).quantize(Decimal(1).scaleb(-nd), ROUND_HALF_UP), sg + "f")
def kb(r): return f"{r // 1000}"
def pc(x, nd=1): return rd(100 * x, nd)


def run(A):
    P, L, W = A.PAPER, A.LETTER, A.WORD
    need = lambda doc, ph, src: A.need(G, doc, ph, src)
    both = lambda ph, src: [need(d, ph, src) for d in (P, L)]
    fact = lambda what, ok, src: A.fact(G, what, ok, src)
    lit = lambda t, i: A.lit(t, A.EXEMPT[i])
    gt = lambda p: {r["test"]: r for r in A.tsv(p)}  # global_test.tsv: Mantel rho is in the column U_statistic of the row mantel
    mantel = lambda p: float(gt(p)["mantel"]["U_statistic"])
    fin = A.tsv("data/all-vs-all.1Mb.p95.id95.len.final33.tsv")  # final calls: 18,794 flanks, md5 equal to the cluster w500final33.f773342.calls.tsv (MANIFEST.tsv)
    CI = lit("95", 4); F3a, F3b, ED3 = lit("3a", 0), lit("3b", 0), lit("3", 0)  # figure labels of the legends

    # ---------------------------------------------------------------- per-pair tables (Fig. 3a, Extended Data Fig. 3)
    SQ = {k: A.tsv(f"data/final33/human_{k}_{RES20}bp_seqlevel.tsv") for k in DS}
    rho = {k: spearmanr([float(r["jaccard"]) for r in v], [float(r["hic_contact_norm"]) for r in v])[0] for k, v in SQ.items()}
    n = {k: len(v) for k, v in SQ.items()}; src_sq = f"data/final33/human_*_{RES20}bp_seqlevel.tsv"
    PD = {r["dataset"]: r for r in A.tsv(FC + "pair_dependency/human_pair_dependency.tsv")}; src_pd = FC + "pair_dependency/human_pair_dependency.tsv"
    fact("the bootstrap table (computed on data/final33) has the Spearman rho and the pair count that we recompute from data/final33", all(abs(float(PD[DS[k]]["rho"]) - rho[k]) < 5e-5 and int(PD[DS[k]]["pairs"]) == n[k] for k in DS), src_pd)
    ci = lambda k: f"{float(PD[DS[k]]['boot_ci95_lo']):.2f}-{float(PD[DS[k]]['boot_ci95_hi']):.2f}"
    po, hi, ci_, ch = "HG002_porec", "HG002_hic", "HG002_cifi", "CHM13_hic"
    need(P, f"pointwise Spearman ρ = {rho[po]:.3f}, n = {n[po]:,}, {CI}% interval {ci(po)} from a bootstrap over chromosome ends)", src_pd)
    need(P, f"with contact also rising with similarity in CHM13 Hi-C, HG002 Hi-C and HG002 CiFi (ρ = {rho[ch]:.3f}, {rho[hi]:.3f} and {rho[ci_]:.3f}, intervals {ci(ch)}, {ci(hi)} and {ci(ci_)}", src_pd)
    need(P, f"CHM13 Hi-C (a second genome, ρ = {rho[ch]:.3f}, n = {n[ch]:,})", src_sq); need(P, f"different assay, ρ = {rho[hi]:.3f}, n = {n[hi]:,})", src_sq)  # the Fig. 3a reference before it is a \ref that the plain text keeps as a macro
    zc = [float(r["hic_contact_norm"]) == 0 for r in SQ[ci_]]; nz = len(zc) - sum(zc)
    fact("CiFi at 20 kb is the sparsest assay (largest share of zero-contact pairs)", all(sum(float(r["hic_contact_norm"]) == 0 for r in SQ[k]) / n[k] < sum(zc) / n[ci_] for k in DS if k != ci_), src_sq)
    need(P, f"HG002 CiFi (chromosome conformation capture sequenced with PacBio high-fidelity reads, ρ = {rho[ci_]:.3f}, n = {n[ci_]:,}, CiFi is the sparsest assay, \\sim{pc(sum(zc) / n[ci_], 0)}% of pairs zero-contact, consistent with the weakest effect size, {nz} of the {n[ci_]:,} pairs have non-zero contact)", src_sq)
    # pair structure of Fig. 3a
    seq = {}
    for r in SQ[po]: seq[r["seq_a"]] = r["chr_a"]; seq[r["seq_b"]] = r["chr_b"]
    arms = {r["arm_a"] for r in SQ[po]} | {r["arm_b"] for r in SQ[po]}; ns = len(seq); allp = ns * (ns - 1) // 2
    same = sum(seq[a] == seq[b] for a in seq for b in seq if a < b); jz = [float(r["jaccard"]) for r in SQ[po] if float(r["jaccard"]) == 0]
    fact("the Pore-C table holds every pair of PHR sequences on different chromosomes and no other", allp - same == n[po], src_sq)
    fact("Hi-C table has the same pairs as the Pore-C table", {(r["seq_a"], r["seq_b"]) for r in SQ[hi]} == {(r["seq_a"], r["seq_b"]) for r in SQ[po]}, src_sq)
    seq_ci = {r["seq_a"] for r in SQ[ci_]} | {r["seq_b"] for r in SQ[ci_]}; miss = [s for s in seq if s not in seq_ci]; seq_ch = {r["seq_a"] for r in SQ[ch]} | {r["seq_b"] for r in SQ[ch]}
    fact("CiFi lacks exactly one PHR sequence of the Pore-C table, on chr13 p", len(miss) == 1 and miss[0].endswith("chr13_parm"), src_sq)
    need(P, f"The {n[po]:,} dots are all pairs of the {ns} HG002 PHR sequences on {len(arms)} arms ({allp:,} pairs) minus the {same} pairs on the same chromosome, with no filter on similarity, so the {len(jz)} pairs that share no graph node sit on the vertical axis at Jaccard {min(jz):g}.", src_sq)
    need(P, f"CiFi lacks one PHR sequence of chr13p, and CHM13 has {len(seq_ch)} PHR sequences.", src_sq)
    need(L, f"These are PHR pairs with Jaccard similarity {min(jz):g}, which share no graph node, {len(jz)} of {n[po]:,} pairs in HG002 Pore-C.", src_sq)
    need(L, f"In HG002 the {ns} PHR sequences on {len(arms)} arms give {allp:,} pairs, and removing the {same} pairs on the same chromosome leaves the {n[po]:,} pairs of Fig. {F3a}.", src_sq)
    need(L, f"HG002 Hi-C has the same {n[hi]:,} pairs, and the other panels differ for two reasons.", src_sq)
    import subprocess; sub = re.search(r"\$n = (\d)\{,\}(\d{3})\$\), and HG002 CiFi", subprocess.run(["git", "-C", str(A.ROOT), "show", "cc7921d:submission/paper.tex"], check=True, capture_output=True, text=True).stdout.replace("\n", " ")); sub = f"{sub[1]},{sub[2]}"  # HG002 Hi-C n of the submitted ED legend
    need(L, f"The {sub} pairs of the submitted HG002 Hi-C panel came from an earlier run whose pair filter we could not reconstruct, and the final panel uses all {n[hi]:,} pairs, as Pore-C does", "git show cc7921d:submission/paper.tex + " + src_sq)
    need(L, f"CiFi ({n[ci_]:,}) lacks one PHR sequence of chr13p, and CHM13 Hi-C ({n[ch]:,}) comes from a different genome with {len(seq_ch)} PHR sequences.", src_sq)
    s50 = {r["test"]: r for r in A.tsv(FC + "seqlevel/HG002_cifi_50000bp_seqlevel_summary.tsv")}; n50, nz50 = int(s50["all_pairs"]["n_pairs"]), int(s50["nonzero_contact"]["n_pairs"])
    need(L, f"At {kb(RES50)} kb, {n50 - nz50:,} of the {n50:,} CiFi pairs have zero contact, which leaves {nz50} non-zero pairs.", FC + "seqlevel/HG002_cifi_50000bp_seqlevel_summary.tsv")
    need(L, f"At {kb(RES20)} kb, the resolution of Extended Data Fig. {ED3}, {nz} of the {n[ci_]:,} pairs have non-zero contact, and the legend gives this number.", src_sq)
    # largest cells of the Pore-C matrix of Fig. 3b
    mx = list(csv.reader(io.StringIO(A.raw("data/final33/hg002_porec_contact_matrix_20000bp.tsv")), delimiter="\t")); hd = mx[0][1:]
    cells = sorted(((float(v), r[0], hd[j]) for i, r in enumerate(mx[1:]) for j, v in enumerate(r[1:]) if j > i), reverse=True)
    arm = lambda a: re.sub(r"_(MATERNAL|PATERNAL)", "", a); top = 20; k_same = sum(arm(a) == arm(b) for _, a, b in cells[:top])
    fact("the largest cell of the Pore-C matrix joins the two copies of one arm", arm(cells[0][1]) == arm(cells[0][2]), "data/final33/hg002_porec_contact_matrix_20000bp.tsv")
    need(P, f"and the two copies of one arm give the largest value and {k_same} of the {top} largest cells)", "data/final33/hg002_porec_contact_matrix_20000bp.tsv")

    # ---------------------------------------------------------------- B/W and Mantel on the pair sets (scripts/hic/bw_mantel_pairsets.tsv)
    BWT = "scripts/hic/bw_mantel_pairsets.tsv"; T = A.tsv(BWT)
    bw = {(r["run"], r["partition"], r["pairs"]): r for r in T if r["statistic"] == "BW"}; mt = {(r["run"], r["pairs"]): r for r in T if r["statistic"] == "mantel"}
    b4 = lambda run, ps: float(bw[(run, "freq754", ps)]["BW"]); fA, pA, fI, pI = b4("flank_HG002_hic_20000", "all"), b4("HG002_hic_20000", "all"), b4("flank_HG002_hic_20000", "inter"), b4("HG002_hic_20000", "inter")
    fact("the submitted Hi-C B/W values are reproduced by the run partition with all pairs (0.0013 and 0.028)", (f"{float(bw[('flank_HG002_hic_20000', 'run', 'all')]['BW']):.4f}", f"{float(bw[('HG002_hic_20000', 'run', 'all')]['BW']):.3f}") == ("0.0013", "0.028"), BWT)
    need(L, f"On the final PHR set with the final partition, all pairs give {fA:.4f} and {pA:.4f}, and without the {int(float(bw[('HG002_hic_20000', 'freq754', 'inter')]['n_dropped_same_chrom']))} pairs {fI:.4f} and {pI:.4f}, so leaving out these pairs, as the definition says, raises the flank value {fI / fA:.0f}-fold and the PHR value {pI / pA:.0f}-fold", BWT)
    fo = lambda g, res, part, c: float(bw[(("" if res == 50000 or res == 20000 else "phr_") + f"{g}_hic_{res}", part, "inter")][c + "_mean"]) / float(bw[(f"flank_{g}_hic_{res}", part, "inter")][c + "_mean"])
    ga = lambda g, res, part, c: float(bw[(("" if res == 50000 or res == 20000 else "phr_") + f"{g}_hic_{res}", part, "inter")][c + "_mean"]) - float(bw[(f"flank_{g}_hic_{res}", part, "inter")][c + "_mean"])
    cmb = [(g, res, part) for g in ("HG002", "CHM13") for res in (50000, 20000, 10000) for part in ("freq754", "run")]; gr = [ga(*c, "within") / ga(*c, "between") for c in cmb]
    fact("PHR windows over flanks: between-community contact rises more than within-community contact, and both rise, in every genome, bin size and partition", all(fo(*c, "between") > fo(*c, "within") > 1 for c in cmb), BWT)
    need(P, f"({fo('HG002', 50000, 'freq754', 'between'):.1f}-fold against {fo('HG002', 50000, 'freq754', 'within'):.1f}-fold in HG002 Hi-C at {kb(50000)} kb, {fo('CHM13', 50000, 'freq754', 'between'):.1f}-fold against {fo('CHM13', 50000, 'freq754', 'within'):.1f}-fold in CHM13), so B/W rises, although the PHR windows add {min(gr):.0f} to {max(gr):.0f} times more contact within communities than between them", BWT)
    ra = bw[("HG002_hic_20000", "run", "all")]; npair = int(float(ra["n_within"]) + float(ra["n_between"]))
    need(L, f"The submitted values, {float(bw[('flank_HG002_hic_20000', 'run', 'all')]['BW']):.4f} for flanks and {float(ra['BW']):.3f} for PHR windows, are HG002 Hi-C at {kb(RES20)} kb over all {npair:,} pairs of the {A.grab(BWT.replace('.tsv', '.log'), r'flank_HG002_hic_20000: \S+ (\d+) haplotype arms', int)} PHR sequences, including the {int(float(bw[('HG002_hic_20000', 'freq754', 'inter')]['n_dropped_same_chrom']))} pairs on the same chromosome", BWT + " + " + BWT.replace(".tsv", ".log"))
    NPERM = A.grab("scripts/hic/bw_mantel_pairsets.log", r"(\d+) permutations", int); PB = f"10^{round(math.log10(1 / NPERM))}"
    for k, nm in (("HG002_hic_50000", "hg002_hic_50000"), ("HG002_hic_20000", "hg002_hic_20000"), ("HG002_porec_50000", "hg002_porec_50000"), ("HG002_porec_20000", "hg002_porec_20000"),
                  ("CHM13_hic_50000", "chm13_hic_50000"), ("HG002_cifi_50000", "hg002_cifi_50000"), ("flank_HG002_hic_50000", "flank_HG002_hic_50000"), ("flank_CHM13_hic_50000", "flank_CHM13_hic_50000"),
                  ("phr_HG002_hic_10000", "phr_HG002_hic_10000")):
        f = (FC + "flank/" + nm + ".global_test.tsv") if nm.startswith(("flank", "phr")) else (FC + "global_test/" + k + ".global_test.tsv")
        fact(f"Mantel rho of all pairs in bw_mantel_pairsets.tsv equals the final33_contact table for {k}", abs(float(mt[(k, "all")]["rho"]) - mantel(f)) < 1e-6, f"{BWT}, {f}")
    fact("every Mantel p in bw_mantel_pairsets.tsv is at most the smallest p of the permutation test", all(float(r["p_perm"]) <= 1 / NPERM for r in T if r["statistic"] == "mantel"), BWT)
    nb = lambda run: int(float(bw[(run, "freq754", "inter")]["n_within"])) + int(float(bw[(run, "freq754", "inter")]["n_between"]))
    bwv = lambda run, pairs="inter": float(bw[(run, "freq754", pairs)]["BW"]); mv = lambda run, pairs="inter": float(mt[(run, pairs)]["rho"]); mn = lambda run, pairs="inter": int(float(mt[(run, pairs)]["n_pairs"]))
    h50, h20, c50 = f"HG002_hic_{RES50}", f"HG002_hic_{RES20}", f"CHM13_hic_{RES50}"; f50, f20, fc50 = f"flank_HG002_hic_{RES50}", f"flank_HG002_hic_{RES20}", f"flank_CHM13_hic_{RES50}"
    fact("B/W pairs and Mantel pairs are the same pairs of arm copies as the per-pair tables (2,830 and 688)", nb(h50) == nb(f50) == nb(h20) == n[hi] and nb(c50) == n[ch], f"{BWT}, {src_sq}")
    fact("PHR and flank windows have the same pairs in B/W and in Mantel", len({mn(h50), mn(f50), mn(h20), mn(f20), mn(f"HG002_porec_{RES20}")}) == 1 and mn(c50) == mn(fc50), BWT)
    fact("the dropped same-chromosome pairs of the B/W table are the pairs removed in the legend of Fig. 3a", int(float(bw[(f"HG002_porec_{RES20}", "freq754", "inter")]["n_dropped_same_chrom"])) == same, f"{BWT}, {src_sq}")
    gen = {"HG002": (h50, f50), "CHM13": (c50, fc50)}
    pbw = f"is {bwv(h50):.4f} in PHR windows and {bwv(f50):.4f} in the flanks at {kb(RES50)} kb, and {bwv(h20):.4f} against {bwv(f20):.4f} at {kb(RES20)} kb"
    pm = f"{mv(h50):.3f} against {mv(f50):.3f} in HG002 Hi-C ({mn(h50):,} pairs of arms on different chromosomes) and {mv(c50):.3f} against {mv(fc50):.3f} in CHM13 Hi-C ({mn(c50):,} pairs)"
    need(P, f"over the {nb(h50):,} pairs of arm copies on different chromosomes, the binary contrast B/W (between/within, the mean contact of between-community arm pairs divided by that of within-community arm pairs) {pbw}, which places the unique-sequence flanks above the PHR windows (lower B/W, stronger within-community contact), whereas the arm-level Mantel ρ between sequence similarity and contact does the opposite at {kb(RES50)} kb, {pm} (p<{PB}).", BWT)
    need(L, f"Over the {nb(h50):,} pairs of HG002 arm copies on different chromosomes, the binary contrast B/W {pbw} (HG002 Hi-C).", BWT)
    need(L, f"The arm-level Mantel ρ between sequence similarity and contact at {kb(RES50)} kb orders the two window types the other way, {mv(h50):.3f} against {mv(f50):.3f} in HG002 ({mn(h50):,} pairs of arms on different chromosomes) and {mv(c50):.3f} against {mv(fc50):.3f} in CHM13 ({mn(c50):,} pairs).", BWT)
    fact("the B/W of the flank windows is below the B/W of the PHR windows at 50 and 20 kb in HG002 Hi-C (a lower B/W means stronger enrichment, so the flanks look more enriched)", bwv(f50) < bwv(h50) and bwv(f20) < bwv(h20), BWT)
    fact("the Mantel rho is higher in PHR windows than in flanks in both genomes at 50 kb", mv(h50) > mv(f50) and mv(c50) > mv(fc50), BWT)
    # resolutions: PHR above flank in both genomes at each resolution, gap widens as bins get finer
    ph = {RES10: f"phr_HG002_hic_{RES10}", RES20: h20, RES50: h50}; fl = {r: f"flank_HG002_hic_{r}" for r in ph}; pc_ = {RES10: f"phr_CHM13_hic_{RES10}", RES20: f"CHM13_hic_{RES20}", RES50: c50}; fc = {r: f"flank_CHM13_hic_{r}" for r in ph}
    rs = sorted(ph); gap = lambda a, b: [mv(a[r]) - mv(b[r]) for r in rs]
    fact("PHR windows exceed the flanks in both genomes at every resolution", all(g > 0 for g in gap(ph, fl) + gap(pc_, fc)), BWT)
    tri = lambda a: ", ".join(f"{mv(a[r]):.3f}" for r in rs[:-1]) + f" and {mv(a[rs[-1]]):.3f}"
    need(P, f"At {', '.join(kb(r) for r in rs[:-1])} and {kb(rs[-1])} kb, the Mantel ρ is {tri(ph)} for the PHR windows against {tri(fl)} for the flanks in HG002 Hi-C, and {tri(pc_)} against {tri(fc)} in CHM13 Hi-C.", BWT)
    fact("the gap between PHR windows and flanks widens as bins get finer in both genomes", all(g[0] > g[1] > g[2] for g in (gap(ph, fl), gap(pc_, fc))), BWT)
    need(P, f"On the Mantel ρ the PHR windows exceed the flanks in both genomes at each of the {W[len(rs)]} resolutions tested, and the gap widens as bins get finer ({kb(rs[0])} kb: {mv(ph[rs[0]]):.3f} against {mv(fl[rs[0]]):.3f} in HG002, {mv(pc_[rs[0]]):.3f} against {mv(fc[rs[0]]):.3f} in CHM13).", BWT)
    FK = A.grab("scripts/community_rerun/graph_flank_stats.sbatch", r'EXTRA="--flanking-kb (\d+)"', int)
    both(f"The {FK} kb immediately centromere-ward of each PHR lies outside it", "scripts/community_rerun/graph_flank_stats.sbatch")
    need(P, f"The same rule gives the uniquely mappable share of the {FK} kb flank sequence quoted in the Results", "scripts/community_rerun/graph_flank_stats.sbatch")
    # letter minor point 7 and referee 3 major point 4
    m3 = lambda run, pairs: bwv(run, pairs)
    sub = float(gt("data/hg002_porec_global_test_20000bp.tsv")["within_vs_between"]["between_mean"]) / float(gt("data/hg002_porec_global_test_20000bp.tsv")["within_vs_between"]["within_mean"])
    pr = f"HG002_porec_{RES20}"; srcsub = f"data/hg002_porec_global_test_{RES20}bp.tsv (the table of the submitted Fig. 3b), {BWT}"
    need(L, f"The B/W of Fig. {F3b} is HG002 Pore-C at {kb(RES20)} kb, {sub:.3f} in the submitted figure and {bwv(pr):.3f} on the final PHR set.", srcsub)
    need(L, f"The submitted value also counted the {same} pairs of arm copies on the same chromosome, among them the maternal and paternal copies of each arm, which share a community and have the highest contacts of the matrix, and on the final set that count gives {bwv(pr, 'all'):.3f}.", srcsub)
    need(L, f"The Results give HG002 Hi-C at {kb(RES20)} kb, {bwv(h20):.4f} for PHR windows and {bwv(f20):.4f} for flanks, and at {kb(RES50)} kb {bwv(h50):.4f} and {bwv(f50):.4f}.", BWT)
    need(L, f"The Methods give CHM13 Hi-C at {kb(RES50)} kb, {bwv(c50):.4f} and {bwv(fc50):.4f}.", BWT)
    need(L, f"contacts between the PHR regions of two arms on different chromosomes ({nb(h50):,} pairs in HG002, {nb(c50)} in CHM13)", BWT)
    need(L, f"so the flanks ({bwv(f20):.4f}) show stronger enrichment than the PHR windows ({bwv(h20):.4f}) at {kb(RES20)} kb in HG002 Hi-C, over the {nb(h50):,} pairs of arm copies on different chromosomes.", BWT)
    need(L, f"We now report this, together with the arm-level Mantel ρ, which orders the two window types the other way (at {kb(RES50)} kb, {mv(h50):.3f} for PHR windows against {mv(f50):.3f} for flanks over {mn(h50)} arm pairs in HG002, {mv(c50):.3f} against {mv(fc50):.3f} over {mn(c50)} in CHM13).", BWT)
    need(L, f"The B/W of Fig. {F3b} ({sub:.3f} submitted, {bwv(pr):.3f} on the final PHR set without the pairs on the same chromosome) comes from a different assay, HG002 Pore-C at {kb(RES20)} kb", srcsub)
    # Fig. 3b legend
    need(P, f"Within-community contacts between arms on different chromosomes are enriched (HG002 Pore-C at {kb(RES20)} kb, B/W = {bwv(pr):.3f}, between/within, {nb(pr):,} pairs, one-sided p = {A.sci(float(next(r["p_BW"] for r in A.tsv("scripts/hic/bw_community_permutation.tsv") if r["run"] == pr)))} when we permute the communities over the arms).", BWT + " + scripts/hic/bw_community_permutation.tsv")
    need(P, f"in the same HG002 Pore-C map at {kb(RES20)} kb (log scale", src_sq); need(P, f"HG002 Pore-C contact matrix at {kb(RES20)} kb, ordered by arm-level community", src_sq)
    # mouse panel of the Fig. 3 legend
    mres = A.grab("submission/scripts/figures/make_fig4c_mouse_zygotene.R", r'RES <- "(\d+)bp"', int); mfl = A.grab("submission/scripts/figures/make_fig4c_mouse_zygotene.R", r"(\d+) Mb flank\.", int)
    need(P, f"{kb(mres)} kb contacts over {mfl} Mb flanks", "submission/scripts/figures/make_fig4c_mouse_zygotene.R")

    # ---------------------------------------------------------------- read-level simulation, depth calibration, subtraction
    gtm = lambda p: gt(p)["mantel"]; src_nul = NC + "global_test/null_*_50000.global_test.tsv"
    nul = {k: mantel(NC + f"global_test/null_{k}_{RES50}.global_test.tsv") for k in ("hic_hg002_clean", "hic_hg002_realistic", "hic_chm13_clean", "hic_chm13_realistic", "porec_realistic_mq1")}
    hic_n = [v for k, v in nul.items() if k.startswith("hic_")]; nulp = nul["porec_realistic_mq1"]
    need(P, f"The simulated matrices alone gave an arm-level Mantel ρ of {min(hic_n):.3f} to {max(hic_n):.3f} in Hi-C and {nulp:.3f} in Pore-C at {kb(RES50)} kb, as high as the observed values", src_nul)
    need(L, f"The simulated matrices alone give an arm-level Mantel ρ of {min(hic_n):.3f} to {max(hic_n):.3f} in Hi-C and {nulp:.3f} in Pore-C at {kb(RES50)} kb, as high as the observed values", src_nul)
    need(L, f"placement errors alone give an arm-level Mantel ρ of {min(hic_n):.3f} to {max(hic_n):.3f} in Hi-C against {nulp:.3f} in Pore-C.", src_nul)
    obs = {"hic": mv(h50, "all"), "chm": mv(c50, "all"), "porec": mv(f"HG002_porec_{RES50}", "all")}
    fact("the simulated Mantel values are as high as the observed ones (every simulated Hi-C value above the observed HG002 Hi-C value, Pore-C above the observed Pore-C value)", min(hic_n) > obs["hic"] and nulp > obs["porec"], f"{src_nul}, {BWT}")
    # Spearman rho of the placement rate against Jaccard (clean HG002 Hi-C null)
    mis = collections.defaultdict(float)
    for r in A.tsv(NS + "hg002_null_pk40.misassign.tsv"):
        if arm(r["end_a"]) != arm(r["end_b"]): mis[frozenset((r["end_a"], r["end_b"]))] += float(r["rate"]) / 2
    bed = {(l.split("\t")[0], int(l.split("\t")[1])): l.rstrip("\n").split("\t")[3] for l in A.raw(S + "final33/hg002_phr.bed").splitlines()}
    def end(s):  # HG002#1#chr10:2204-72204_chr10_parm -> chr10_PATERNAL_p (haplotype 1 is PATERNAL, checked against the BED coordinates)
        h, rest = s.split("#")[1], s.split("#")[2]; ch_, rg = rest.split("_")[0].split(":"); k = (f"{ch_}_{'PATERNAL' if h == '1' else 'MATERNAL'}", int(rg.split("-")[0]))
        if k not in bed: raise SystemExit(f"FATAL {s} has no PHR region in {S}final33/hg002_phr.bed")
        return bed[k]
    X = [(mis.get(frozenset((end(r["seq_a"]), end(r["seq_b"]))), 0.0), float(r["jaccard"])) for r in SQ[po]]; rsim = spearmanr([x[0] for x in X], [x[1] for x in X])[0]; srcm = f"{NS}hg002_null_pk40.misassign.tsv, {S}final33/hg002_phr.bed, {src_sq}"
    need(P, f"(Spearman ρ={rsim:.3f} over {len(X):,} pairs)", srcm); need(L, f"with Spearman ρ = {rsim:.3f} over {len(X):,} pairs.", srcm); need(L, f"(ρ = {rsim:.3f})", srcm)
    # depth calibration: share of the observed contacts between PHRs that the errors explain
    cal = lambda n_: {r["measure"]: float(r["value"]) for r in A.tsv(NS + f"calib/{n_}.summary.tsv")}; ch_h, ch_c, ch_p, ch_i = cal("hg002_hic_wprof"), cal("chm13_hic_wprof"), cal("hg002_porec_mq1_wprof"), cal("hg002_cifi_mq1")
    hi_ = lambda c: c["expected_hi_over_observed"]; lo_ = lambda c: c["expected_lo_over_observed"]
    ex = (f"placement errors explain up to {pc(hi_(ch_h))}% of the contacts between PHRs in HG002 Hi-C, up to {pc(hi_(ch_c))}% in CHM13 Hi-C, {pc(lo_(ch_p))}% to {pc(hi_(ch_p))}% in Pore-C and {pc(lo_(ch_i))}% to {pc(hi_(ch_i))}% in CiFi.")
    srcc = NS + "calib/{hg002_hic_wprof,chm13_hic_wprof,hg002_porec_mq1_wprof,hg002_cifi_mq1}.summary.tsv"
    need(P, f"Scaled to the depth of each dataset, {ex}", srcc); need(L, f"Scaled to the depth of each dataset, {ex}", srcc)
    # subtraction of the upper bound of the expected errors
    NPS = A.grab("scripts/hic/contact_stats.sbatch", r"--n-permutations (\d+)", int); PBS = f"10^{round(math.log10(1 / NPS))}"
    cr = lambda n_, r: gt(NS + f"corrected_res/{n_}.{r}.global_test.tsv")["mantel"]; crv = lambda n_, r: float(cr(n_, r)["U_statistic"])
    assays = ("hg002_hic_wprof", "chm13_hic_wprof", "hg002_porec_wprof", "hg002_porec_mq0_wprof", "hg002_cifi_mq0")
    fact("every corrected Mantel test has p below 1 over the number of permutations (zero extreme permutations)", all(float(cr(a, r)["p_value"]) < 1 / NPS for a in assays for r in (RES50, RES20)), NS + "corrected_res/*.global_test.tsv")
    two = lambda a: f"{crv(a, RES50):.3f} and {crv(a, RES20):.3f}"; hc = ("hg002_hic_wprof", "chm13_hic_wprof", "hg002_porec_wprof", "hg002_porec_mq0_wprof", "hg002_cifi_mq0"); srcr = NS + "corrected_res/*.global_test.tsv"
    need(P, f"stayed significant in every assay (p<{PBS}, {NPS:,} permutations): {crv(hc[0], RES50):.3f} at {kb(RES50)} kb and {crv(hc[0], RES20):.3f} at {kb(RES20)} kb in HG002 Hi-C, {two(hc[1])} in CHM13 Hi-C, {two(hc[2])} in Pore-C, {two(hc[3])} in Pore-C with multi-mapping reads kept, and {two(hc[4])} in CiFi with multi-mapping reads kept.", srcr)
    need(L, f"stays significant in every assay (p < {PBS}, {NPS:,} permutations).", srcr)
    need(L, f"At {kb(RES50)} and {kb(RES20)} kb it is {two(hc[0])} in HG002 Hi-C, {two(hc[1])} in CHM13 Hi-C, {two(hc[2])} in Pore-C, {two(hc[3])} in Pore-C with multi-mapping reads kept, and {two(hc[4])} in CiFi with multi-mapping reads kept.", srcr)
    # attribution to placement errors
    po50 = f"HG002_porec_{RES50}"; a_, b_ = mv(h50, "all"), mv(po50, "all"); c_, d_ = crv(hc[0], RES50), crv(hc[2], RES50)
    r3 = lambda x: float(rd(x, 3)); dif = lambda x, y: rd(r3(x) - r3(y), 3); removed = (1 - r3(r3(c_) - r3(d_)) / r3(r3(a_) - r3(b_)))  # differences of the printed values
    need(P, f"(arm-level Mantel ρ {a_:.3f} against {b_:.3f} over all {mn(h50, 'all')} arm pairs at {kb(RES50)} kb, the pair set of the corrected values)", f"{BWT}, {srcr}")
    need(P, f"After the correction the two assays give {c_:.3f} and {d_:.3f}, so the correction removes {pc(removed, 0)}% of the difference.", f"{BWT}, {srcr}")
    need(L, f"In the simple Mantel test over all {mn(h50, 'all')} arm pairs, the pair set of the corrected values, HG002 Hi-C exceeds HG002 Pore-C ({a_:.3f} against {b_:.3f}), a difference of {dif(a_, b_)}.", f"{BWT}, {srcr}")
    need(L, f"After we subtract the expected errors, the arm-level Mantel ρ at {kb(RES50)} kb is {c_:.3f} in HG002 Hi-C and {d_:.3f} in Pore-C, a difference of {dif(c_, d_)}, so the correction removes {pc(removed, 0)}% of the gap.", f"{BWT}, {srcr}")
    # Hi-C with uniquely mapped reads
    mq = f"{NS}rebalance/hg002_mapq2_default.{RES50}.global_test.tsv"; mqc = f"{NS}rebalance/chm13_mapq2_madmax0.{RES50}.global_test.tsv"
    fact("both MAPQ >= 2 tests have p below 1 over the number of permutations", all(float(gt(p)["mantel"]["p_value"]) < 1 / NPS for p in (mq, mqc)), f"{mq}, {mqc}")
    mqp = f"gave ρ={mantel(mq):.3f} in HG002 and {mantel(mqc):.3f} in CHM13 at {kb(RES50)} kb (p<{PBS})."
    need(P, f"on both reads {mqp}", f"{mq}, {mqc}"); need(L, f"on both reads, and the arm-level Mantel ρ is {mantel(mq):.3f} in HG002 and {mantel(mqc):.3f} in CHM13 at {kb(RES50)} kb (p < {PBS}).", f"{mq}, {mqc}")
    thr = sorted({int(t) for t in re.findall(r"MAPQ >= (\d+) on both reads", A.raw(NC + "mapq_filter_counts.txt"))}); mq2 = thr[-1]
    pr1 = A.grab("scripts/hic/porec_mapq_rerun.sbatch", r"parse2 default --min-mapq (\d+)", int)
    need(P, f"with mapping quality (MAPQ) \\geq{mq2} on both reads", NC + "mapq_filter_counts.txt")
    for ph in (f"Hi-C reads with MAPQ ≥ {mq2}, covariates", f"rebuilt Hi-C with reads of MAPQ ≥ {mq2},", f'"Hi-C with MAPQ ≥ {mq2} reads"'): need(L, ph, NC + "mapq_filter_counts.txt")
    need(L, f"`pairtools parse2` default `--min-mapq {pr1}`", "scripts/hic/porec_mapq_rerun.sbatch")  # the paper sentence is in the section of contact_methods
    need(L, f"We rebuilt the Hi-C matrices with pairs that have MAPQ ≥ {mq2} on both reads", NC + "mapq_filter_counts.txt")
    # error profiles of the simulation (letter, major point 4)
    ER = lambda p: {(r.get("mate", r.get("set")), r["min_mapq"]): r for r in A.tsv(p)}
    MATE = "1"; sim_e = ER(NC + "errrate/errrate6_hg002_m1.rates.tsv")[("sim", "0")]; real_e = ER(NS + "realistic/hg002_hic_whole.real_rates.tsv")[(MATE, "0")]
    rb = {int(r["min_mapq"]): r for r in A.tsv(NS + "realistic/null_wprof_pk40.rates_by_mapq.tsv")}; tot = A.raw(NC + "mapq_filter_counts.txt").splitlines()[0]
    real_m = {int(a): int(b) for a, b in re.findall(r"MAPQ >= (\d+) on both reads (\d+)", tot)}; tt = int(re.search(r"total (\d+)", tot).group(1)); m1_, m2_ = thr[0], thr[-1]
    need(L, f"(HG002 Hi-C read {MATE} mismatches per aligned base {pc(float(sim_e['mismatch_per_base']), 2)}% simulated against {pc(float(real_e['mismatch_per_base']), 2)}% real, pairs passing mapping quality (MAPQ) ≥ {m1_} {pc(int(rb[m1_]['pairs']) / int(rb[0]['pairs']))}% against {pc(real_m[m1_] / tt)}%, MAPQ ≥ {m2_} {pc(int(rb[m2_]['pairs']) / int(rb[0]['pairs']))}% against {pc(real_m[m2_] / tt)}%).",
         f"{NS}realistic/null_wprof_pk40.rates_by_mapq.tsv, {NC}mapq_filter_counts.txt, {NC}errrate/errrate6_hg002_m1.rates.tsv, {NS}realistic/hg002_hic_whole.real_rates.tsv")

    # ---------------------------------------------------------------- unique bins (letter, major point 4)
    U = S + "uniqbins5/"; UB = "scripts/hic/unique_bins.sbatch"; MO = A.grab("scripts/hic/unique_bins_contacts.py", r'"--min-origin", type=int, default=(\d+)', int); UR = A.grab(UB, r"--res (\d+)", int)
    T5 = A.grab(UB, r"for T in 0\.\d+ (0\.\d+)", float); T1 = A.grab(UB, r"for T in (0\.\d+) 0\.\d+", float)
    need(L, f"We called a {kb(UR)} kb bin uniquely mappable when it has at least {MO} simulated reads, at least {pc(1 - T5, 0)}% of the reads simulated from it return to its own chromosome (maternal or paternal) and at most {pc(T5, 0)}% of the reads placed in it come from another chromosome.", f"{UB}, scripts/hic/unique_bins_contacts.py")
    def reg(p):
        rr = A.tsv(U + p); tot_ = sum(int(r["end"]) - int(r["start"]) for r in rr); uq = sum(int(r["unique_bp"]) for r in rr); return tot_, uq, {arm(r["arm"]).replace("_", "") for r in rr if int(r["unique_bp"]) > 0}
    th, uh, ah = reg("hg002.t0.05.HG002_HiC.regions.tsv"); tc, uc, ac = reg("chm13.t0.05.CHM13_HiC.regions.tsv"); _, uh1, ah1 = reg("hg002.t0.01.HG002_HiC.regions.tsv"); _, uc1, ac1 = reg("chm13.t0.01.CHM13_HiC.regions.tsv")
    mu = {r["contact"]: r for r in A.tsv(U + "mantel.t0.05.unique.tsv") if r["statistic"] == "mantel" and r["subset"] == "all"}; ma = {r["contact"]: r for r in A.tsv(U + "mantel.t0.05.allsame.tsv") if r["statistic"] == "mantel" and r["subset"] == "all"}
    fact("the arms that keep unique bp number the arms of the unique-bin Mantel tests (16 HG002, 14 CHM13)", len(ah) == int(mu["HG002_HiC"]["n_arms"]) and len(ac) == int(mu["CHM13_HiC"]["n_arms"]), f"{U}*.regions.tsv, {U}mantel.t0.05.unique.tsv")
    ACRO = {"chr13p", "chr14p", "chr15p", "chr21p", "chr22p"}
    fact("no acrocentric short arm keeps a unique bin in HG002 or CHM13", not (ACRO & (ah | ac)) and not any(re.sub(r"_", "", a) in ACRO for a in ah | ac), f"{U}*.regions.tsv")
    hm = lambda x: rd(Decimal(x) / Decimal(10 ** 6), 2)
    need(L, f"These bins cover {pc(uh / th)}% of the PHR sequence in HG002 ({hm(uh)} of {hm(th)} Mb, {len(ah)} arms) and {pc(uc / tc)}% in CHM13 ({hm(uc)} of {hm(tc)} Mb, {len(ac)} arms), and no acrocentric short arm keeps any.", f"{U}*.regions.tsv")
    need(L, f"With a {pc(T1, 0)}% limit instead of {pc(T5, 0)}%, {len(ac1)} arms keep a bin in CHM13 and none in HG002, too few for a test.", f"{U}*.t0.01.*.regions.tsv")
    fact("with the 1% limit no HG002 arm keeps a bin", len(ah1) == 0 and uh1 == 0, f"{U}hg002.t0.01.HG002_HiC.regions.tsv")
    lines = A.raw(U + "uniqbins.2955263.lines.txt"); md = {float(x) for x in re.findall(r"regression vs \S+: max abs difference (\S+)", lines)}
    fact("the same code on all bins reproduces the arm-level matrices exactly (maximum difference 0 in every run)", md == {0.0}, U + "uniqbins.2955263.lines.txt")
    AC = {r["contact"]: r for r in A.tsv(S + "armcov5/armcov_rep.inter.tsv") if r["statistic"] == "mantel" and r["subset"] == "all"}; AA = {r["contact"]: r for r in A.tsv(S + "armcov5/armcov_rep.inter.tsv") if r["statistic"] == "mantel" and r["subset"] == "all arms"}
    ac_ = lambda k, c="rho": AC[k][c]; srcu = f"{U}mantel.t0.05.unique.tsv, {S}armcov5/armcov_rep.inter.tsv"
    need(L, f"reproduces the arm-level matrices of the final PHR set exactly (maximum difference {min(md):g}) and their Mantel values over pairs of arms on different chromosomes ({float(ac_('CHM13_HiC')):.3f} in CHM13 Hi-C over {ac_('CHM13_HiC', 'n_pairs')} pairs of the {ac_('CHM13_HiC', 'n_arms')} arms with contacts, {float(ac_('HG002_HiC')):.3f}, {float(ac_('HG002_PoreC')):.3f} and {float(ac_('HG002_CiFi')):.3f} in HG002 Hi-C, Pore-C and CiFi over {ac_('HG002_HiC', 'n_pairs')} pairs).", srcu)
    pu = lambda k: f"{mu[k]['n_arms']} arms, {mu[k]['n_pairs']} pairs, p = {mu[k]['p_perm']}"
    need(L, f"the arm-level Mantel ρ is {float(mu['HG002_HiC']['rho']):.3f} in HG002 Hi-C ({pu('HG002_HiC')}) against {float(ma['HG002_HiC']['rho']):.3f} with all bins of the same arms, {float(mu['CHM13_HiC']['rho']):.3f} in CHM13 Hi-C ({pu('CHM13_HiC')}) against {float(ma['CHM13_HiC']['rho']):.3f}, and {float(mu['HG002_PoreC']['rho']):.3f} in Pore-C ({mu['HG002_PoreC']['n_arms']} arms with contacts, {mu['HG002_PoreC']['n_pairs']} pairs, p = {mu['HG002_PoreC']['p_perm']}) against {float(ma['HG002_PoreC']['rho']):.3f} with all bins of the {ma['HG002_PoreC']['n_arms']} HG002 arms, and CiFi keeps contacts on only {mu['HG002_CiFi']['n_arms']} arms.", f"{U}mantel.t0.05.unique.tsv, {U}mantel.t0.05.allsame.tsv")
    need(L, f"removes {round(100 * (1 - uc / tc)):d} to {rd(100 * (1 - uh / th), 0)}% of the PHR sequence", f"{U}*.regions.tsv")
    def ufrac(s, kind):  # uniquely mappable bp of the flank or PHR intervals of one genome, overall and by arm class (bins of the 5% rule)
        ub = {(r["chrom"], int(r["bin_start"]) // UR) for r in A.tsv(U + f"{s}.t0.05.bins.tsv.xz") if r["unique"] == "1"}; t = {}
        for l in A.raw(U + f"{s}_{kind}.bed").splitlines():
            c, a, b, n = l.split()[:4]; a, b = int(a), int(b); r = re.sub(r"_(MATERNAL|PATERNAL)", "", n).replace("_", "")
            g = "acro" if r in ACRO else "sex" if r[3] in "XY" else "other"; u = sum(max(0, min(b, (k + 1) * UR) - max(a, k * UR)) for k in range(a // UR, (b - 1) // UR + 1) if (c, k) in ub)
            for key in ("all", g): x = t.setdefault(key, [0, 0]); x[0] += b - a; x[1] += u
        return {k: v[1] / v[0] for k, v in t.items()}
    fh, fc, ph_, pcm = ufrac("hg002", "flank"), ufrac("chm13", "flank"), ufrac("hg002", "phr"), ufrac("chm13", "phr"); fsrc = f"{U}*.t0.05.bins.tsv.xz, {U}*_flank.bed, {U}*_phr.bed"
    fact("the PHR intervals and the unique-bin rule reproduce the PHR fractions of the regions tables", (pc(ph_["all"]), pc(pcm["all"])) == (pc(uh / th), pc(uc / tc)), fsrc)
    fact("outside the acrocentric short arms and the sex chromosomes the two genomes give the same flank fraction at one decimal, and the acrocentric flanks have none", pc(fh["other"]) == pc(fc["other"]) and fh["acro"] == fc["acro"] == 0, fsrc)
    for d in (P, L):
        need(d, f"{pc(fh['all'])}% of this flank sequence in HG002 and {pc(fc['all'])}% in CHM13 is uniquely mappable ({pc(fh['other'])}% in both outside the acrocentric short arms and the sex chromosomes, none on the acrocentric short arms)", fsrc)
    need(P, f"against {pc(ph_['all'])}% and {pc(pcm['all'])}% of the PHR sequence, so the flank is mostly unique sequence", fsrc)
    need(P, f"Restricted to the {kb(UR)} kb bins that the simulation marks as uniquely mappable, which keep {pc(uh / th)}% of the PHR sequence in HG002 and {pc(uc / tc)}% in CHM13, the association remains in HG002 Hi-C (ρ={float(mu['HG002_HiC']['rho']):.3f}, {mu['HG002_HiC']['n_pairs']} arm pairs, p={mu['HG002_HiC']['p_perm']}) but not in CHM13 Hi-C ({float(mu['CHM13_HiC']['rho']):.3f}, p={mu['CHM13_HiC']['p_perm']}) or HG002 Pore-C ({float(mu['HG002_PoreC']['rho']):.3f}, p={mu['HG002_PoreC']['p_perm']})", srcu)

    # ---------------------------------------------------------------- partial Mantel (Results and Methods)
    AT = A.raw(S + "armcov5/armcov_rep.inter.txt"); asrc = S + "armcov5/armcov_rep.inter.txt"
    fact("the partial Mantel p of every assay is at most 1 over (1 + permutations)", all(float(r["p_perm"]) <= 1 / NPERM for r in A.tsv(S + "armcov5/armcov_rep.inter.tsv") if r["subset"] in ("all", "all arms") and r["statistic"] in ("mantel", "partial")), S + "armcov5/armcov_rep.inter.tsv")
    PM = {r["contact"]: r for r in A.tsv(S + "armcov5/armcov_rep.inter.tsv") if r["statistic"] == "partial" and r["subset"] == "all"}
    drop = re.findall(r"CHM13_HiC: arms with no contact to any other arm, dropped from the controlled statistics: \[(.*?)\]", AT)[0]; dn = [re.sub(r"'chr(\w+)_([pq])'", r"\1\2", x.strip()) for x in drop.split(",")]
    fact("the one arm without contact in CHM13 Hi-C at 50 kb is 13q", dn == ["13q"], asrc)
    NPC = A.grab("scripts/hic/armcov_partial.sbatch", r"--perm (\d+)", int); PBC = f"10^{round(math.log10(1 / NPC))}"
    fact("partial and simple Mantel are significant in every assay (p at most 1 over the permutations)", all(float(r["p_perm"]) <= 1 / NPC for r in A.tsv(S + "armcov5/armcov_rep.inter.tsv") if r["statistic"] in ("mantel", "partial") and r["subset"] in ("all", "all arms")), asrc)
    k4 = [("CHM13_HiC", "CHM13 Hi-C"), ("HG002_HiC", "HG002 Hi-C"), ("HG002_PoreC", "HG002 Pore-C"), ("HG002_CiFi", "HG002 CiFi")]; fl_ = lambda k: f"{float(ac_(k)):.3f} to {float(PM[k]['rho']):.3f}"
    pr1_ = (f"In one partial Mantel test over the {ac_('HG002_HiC', 'n_pairs')} pairs of arms on different chromosomes in HG002 and {ac_('CHM13_HiC', 'n_pairs')} in CHM13 ({ac_('CHM13_HiC', 'n_arms')} arms, because {dn[0]} has no contact with any other arm in CHM13 Hi-C at {kb(RES50)} kb and cannot enter the contact-propensity covariate, and with {dn[0]}, {AA['CHM13_HiC']['n_pairs']} pairs, the simple Mantel ρ is {float(AA['CHM13_HiC']['rho']):.3f})")
    need(P, pr1_, asrc)
    need(P, f"the correlation falls from {fl_('CHM13_HiC').replace(' to ', ' to ')} in CHM13 Hi-C, from {fl_('HG002_HiC')} in HG002 Hi-C, from {fl_('HG002_PoreC')} in HG002 Pore-C and from {fl_('HG002_CiFi')} in HG002 CiFi, remaining significant throughout (p<{PBC}, Methods).", asrc)
    cp = {k: float(re.search(rf"^{k}\t.*?\n(?:   covariate .*\n)*?   covariate log contact propensity: rho with contact (\S+),", AT, re.M).group(1)) for k, _ in k4}
    cov = {}
    for blk in re.split(r"(?m)^(?=\w+\tmantel\tall arms)", AT)[1:]:
        k = blk.split("\t")[0]; cov[k] = {m.group(1): float(m.group(2)) for m in re.finditer(r"   covariate (.*?): rho with contact (\S+),", blk)}
    fact("contact propensity has the largest absolute rank correlation with contact of all covariates in every assay", all(max(c, key=lambda x: abs(c[x])) == "log contact propensity" for c in cov.values()), asrc)
    fact("rank correlation of contact propensity with contact is positive in every assay", min(cp.values()) > 0, asrc)
    fact("the partial Mantel is lower than the simple Mantel in every assay", all(float(PM[k]["rho"]) < float(ac_(k)) for k, _ in k4), asrc)
    # the run prints each propensity correlation to three decimals only (0.265 in CiFi), so we recompute it from the inputs of the run exactly as contact_controls_r3m3.py --inter does
    def prop_rho(mat, cov):
        rows = [l.split("\t") for l in A.raw(S + "armcov5/" + mat).splitlines()]; lab = rows[0][1:]
        if [r[0] for r in rows[1:]] != lab: raise SystemExit(f"FATAL row and column labels differ in {mat}")
        M = np.array([[float(v) for v in r[1:]] for r in rows[1:]]); M = (M + M.T) / 2; arm_ = [re.sub(r"_(MATERNAL|PATERNAL)_", "_", x) for x in lab]
        if arm_ != lab:  # haplotype-resolved matrices are collapsed to arms by the mean over the haplotype combinations
            u = sorted(set(arm_), key=arm_.index); C = np.zeros((len(u), len(u)))
            for i, x in enumerate(u):
                for j, y in enumerate(u):
                    if i != j: C[i, j] = np.mean([M[p, q] for p in range(len(lab)) if arm_[p] == x for q in range(len(lab)) if arm_[q] == y and p != q])
            lab, M = u, C
        dl = [l.split("\t")[0] for l in A.raw(S + "armcov5/arm_dist_matrix.tsv").splitlines()[1:]]; have = {r["arm"] for r in A.tsv(S + "armcov5/" + cov)}
        called = {f"{m.group(1)}_{m.group(2)}" for r in fin if r["region_start"] != "." for m in [re.search(r"_(chr[0-9XY]+)_(p|q)arm$", r["seq"])]}
        keep = [i for i, x in enumerate(lab) if x in dl and x in called and x in have]; arms_, M = [lab[i] for i in keep], M[np.ix_(keep, keep)]
        def pairs(arms_, M):
            ch_ = [x.rsplit("_", 1)[0] for x in arms_]; I, J = np.triu_indices(len(arms_), k=1); k_ = np.array([ch_[i] != ch_[j] for i, j in zip(I, J)]); return I[k_], J[k_], M.sum(1) - np.diag(M)
        I, J, r = pairs(arms_, M); z = [i for i in range(len(arms_)) if r[i] <= 0]
        if z: k2 = [i for i in range(len(arms_)) if i not in z]; arms_, M = [arms_[i] for i in k2], M[np.ix_(k2, k2)]; I, J, r = pairs(arms_, M)
        lr = np.log10(r); x = lr[I] + lr[J]; return np.corrcoef(rankdata(x), rankdata(M[I, J]))[0, 1], len(arms_), len(I)
    PR = {"CHM13_HiC": "chm13_contact_matrix.tsv", "HG002_HiC": "hg002_contact_matrix.tsv.xz", "HG002_PoreC": "hg002_porec_contact_matrix.tsv", "HG002_CiFi": "hg002_cifi_contact_matrix.tsv"}
    cpx = {k: prop_rho(PR[k], "chm13.armcov_rep.tsv" if k.startswith("CHM13") else "hg002.armcov_rep.tsv") for k, _ in k4}
    fact("the exact propensity correlations rounded to three decimals are the values the run printed, over the same arms and pairs", all(rd(cpx[k][0], 3) == f"{cp[k]:.3f}" and (cpx[k][1], cpx[k][2]) == (int(PM[k]["n_arms"]), int(PM[k]["n_pairs"])) for k, _ in k4), f"{asrc}, {S}armcov5/")
    A.log("exact rank correlation of log contact propensity with contact: " + ", ".join(f"{k} {v[0]:.5f} ({v[1]} arms, {v[2]} pairs)" for k, v in cpx.items()))
    lo_cp, hi_cp = min(v[0] for v in cpx.values()), max(v[0] for v in cpx.values())
    need(P, f"(rank correlation with contact {rd(lo_cp, 2, '+')} to {rd(hi_cp, 2, '+')})", f"{asrc}, {S}armcov5/*_contact_matrix.tsv")
    # Methods
    RL = A.grab("scripts/hic/arm_covariates.py", r"whole (\d+) kb terminal window", int); smp = A.grab("scripts/hic/armcov_partial.sbatch", r"--rep-samples ((?:HG\d+ ?)+)").split()
    need(P, f"Alu and L1 content of the terminal {RL} kb (RepeatMasker, pooled across {W[len(smp)]} individuals because the HG002 annotation could not be used for L1)", "scripts/hic/arm_covariates.py, scripts/hic/armcov_partial.sbatch")
    need(P, f"with {NPC:,} label permutations, on {ac_('HG002_HiC', 'n_pairs')} pairs of {ac_('HG002_HiC', 'n_arms')} arms in each HG002 dataset and {ac_('CHM13_HiC', 'n_pairs')} pairs of {ac_('CHM13_HiC', 'n_arms')} arms in CHM13 Hi-C (arms with contacts).", f"{asrc}, scripts/hic/armcov_partial.sbatch")
    fact("the three HG002 datasets share the same pairs and arms", len({(AC[k]["n_arms"], AC[k]["n_pairs"]) for k in ("HG002_HiC", "HG002_PoreC", "HG002_CiFi")}) == 1, asrc)

    # ---------------------------------------------------------------- matched duplication control
    M = S + "matched_sd/"; MSD = "scripts/hic/matched_sd_select.py"
    def summ(g, lab, r): return {x["set"]: x for x in A.tsv(M + f"{g}/{g}_c0.25_{lab}_{r}.summary.tsv")}["PHR_minus_control"]
    dl = lambda g, lab, r: rd(summ(g, lab, r)["rho"], 3, "+")
    for g, lab in (("hg002", "porec"), ("hg002", "cifi")): fact(f"matched duplications: {g} {lab} PHR minus control has intervals above zero at both resolutions", all(float(summ(g, lab, r)["ci_low"]) > 0 for r in (RES20, RES50)), f"{M}{g}/")
    for g, lab in (("hg002", "hic"), ("chm13", "hic")): fact(f"matched duplications: {g} {lab} PHR minus control has intervals that span zero at both resolutions", all(float(summ(g, lab, r)["ci_low"]) < 0 < float(summ(g, lab, r)["ci_high"]) for r in (RES20, RES50)), f"{M}{g}/")
    def bal(p, xz=False):  # standardized mean differences of the controls against the PHR pairs that found a control (scripts/hic/sd_match_balance.py)
        rows = A.tsv(p); f = lambda r: (float(r["identity"]), math.log10(float(r["aln_len"])), math.log2((float(r["partner_chrsA"]) + float(r["partner_chrsB"])) / 2)); import statistics as st
        phr = {r["phr_pair"]: f(r) for r in rows if r["set"] == "PHR"}; ctl = [(r["phr_pair"], f(r)) for r in rows if r["set"] == "control"]; used = {k for k, _ in ctl}; sd = [st.stdev(x[i] for x in phr.values()) for i in range(3)]
        mp = [v for k, v in phr.items() if k in used]; smd = [(st.mean(v[i] for _, v in ctl) - st.mean(x[i] for x in mp)) / sd[i] for i in range(3)]
        loci = collections.defaultdict(set)
        for r in rows:
            if r["set"] == "control":
                for s_ in "AB": loci[r["class" + s_]].add((r["chr" + s_], r["start" + s_], r["end" + s_]))
        per = collections.Counter(r["phr_pair"] for r in rows if r["set"] == "control")
        return len(phr), len(used), max(abs(x) for x in smd), loci, max(per.values())
    nh, uh_, sh, _, kh = bal(M + "hg002_c0.25.pairs.tsv.xz"); nc, uc_, sc, lc, kc = bal(M + "chm13_c0.25.pairs.tsv"); KC = A.grab(MSD, r'"--k", type=int, default=(\d+)', int); CAL = A.grab(MSD, r'"--caliper", type=float, default=([\d.]+)', float); ED = A.grab(MSD, r'"--end-dist", type=int, default=(\d+)', int)
    fact("no PHR pair has more than the maximum number of controls and some PHR pair has that many", kh == KC and kc == KC, f"{M}*.pairs.tsv, {MSD}")
    allloci = set().union(*lc.values()); psrc = f"{M}chm13_c0.25.pairs.tsv, {M}hg002_c0.25.pairs.tsv.xz"
    need(P, f"matched to the PHR pairs by caliper matching on identity, alignment length and family copy number (caliper {CAL}, up to {W[KC]} controls per PHR pair, without replacement), and computed the same similarity-contact correlation on the PHR pairs that found controls ({uc_} of {nc} in CHM13, {uh_} of {nh} in HG002).", f"{psrc}, {MSD}")
    need(P, f"with both loci at least {ED // 10 ** 6} Mb from chromosome ends and outside acrocentric short arms (interstitial and pericentromeric)", MSD)
    need(L, f"with both loci at least {ED // 10 ** 6} Mb from chromosome ends and outside acrocentric short arms, so interstitial and pericentromeric.", MSD)
    need(L, f"caliper matching on identity, alignment length and family copy number (caliper {CAL}, up to {W[KC]} controls per PHR pair, without replacement).", MSD)
    need(L, f"The PHR pairs that found controls are {uc_} of {nc} in CHM13 and {uh_} of {nh} in HG002, and the standardized mean differences are {rd(sh, 2)} or less in HG002 and", psrc)
    need(L, f"{rd(sc, 2)} or less in CHM13.", psrc)
    need(P, f"Standardized mean differences against these PHR pairs were {rd(sh, 2)} or less in HG002 and", psrc)
    need(P, f"{rd(sc, 2)} or less in CHM13.", psrc)
    need(L, f"In CHM13 the control set has {len(allloci)} loci ({len(lc['interstitial'])} interstitial, {len(lc['peri'])} pericentromeric)", psrc)
    mm = f"PHRs exceed the controls by {dl('hg002', 'porec', RES20)} and {dl('hg002', 'porec', RES50)} in Pore-C at {kb(RES20)} and {kb(RES50)} kb and by {dl('hg002', 'cifi', RES20)} and {dl('hg002', 'cifi', RES50)} in CiFi, with intervals excluding zero, but not in HG002 Hi-C ({dl('hg002', 'hic', RES20)} and {dl('hg002', 'hic', RES50)}) nor in CHM13 Hi-C ({dl('chm13', 'hic', RES20)} and {dl('chm13', 'hic', RES50)}), where the intervals span zero."
    need(P, f"with standardized mean differences of {rd(max(sh, sc), 2)} or less,", psrc)
    need(P, mm, f"{M}*/*_c0.25_*.summary.tsv")
    need(L, f"PHR pairs exceed the matched controls by {dl('hg002', 'porec', RES20)} and {dl('hg002', 'porec', RES50)} in Pore-C at {kb(RES20)} and {kb(RES50)} kb and by {dl('hg002', 'cifi', RES20)} and {dl('hg002', 'cifi', RES50)} in CiFi, with bootstrap intervals that exclude zero.", f"{M}hg002/")
    need(L, f"In HG002 Hi-C the differences are {dl('hg002', 'hic', RES20)} and {dl('hg002', 'hic', RES50)} and in CHM13 Hi-C {dl('chm13', 'hic', RES20)} and {dl('chm13', 'hic', RES50)}, with intervals that span zero.", f"{M}*/")

    # ---------------------------------------------------------------- Referee #5 L193-195: PHRs of the final set
    nphr = sum(r["region_start"] != "." and int(r["region_end"]) - int(r["region_start"]) > 0 for r in fin); nasm = len({"#".join(r["seq"].split("#")[:2]) for r in fin})
    need(L, f"The {nphr:,} PHRs are called across {nasm} assemblies", "data/all-vs-all.1Mb.p95.id95.len.final33.tsv")

    # ---------------------------------------------------------------- layout numbers of the Fig. 4 block that follows the Fig. 3 legend, and a number that is a reference
    R_ = "\\"
    A.exempt(P, R_ + "beginoverpic[scale=1,abs,unit=1pt]fig/MainFigures/Fig4_concerted_evolution.pdf%", A.EXEMPT[0])
    A.exempt(P, R_ + "put(0,299)" + R_ + "textbf" + R_ + "large" + R_ + "sffamily a" + R_ + "put(176,299)" + R_ + "textbf" + R_ + "large" + R_ + "sffamily b" + R_ + "put(0,187)" + R_ + "textbf" + R_ + "large" + R_ + "sffamily c" + R_ + "put(0,77)", A.EXEMPT[0])
