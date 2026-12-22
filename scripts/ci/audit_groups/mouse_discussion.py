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
from scipy.stats import mannwhitneyu, spearmanr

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

    # ---- mouse per-pair Spearman by stage, 1 Mb flanks, 20 kb windows -----------------------------------------------------------------
    rows, src = {}, f"data/mouse_<stage>_phr_{RES}bp_seqlevel.tsv"
    for s in STAGES:
        t = A.tsv(f"data/mouse_{s}_phr_{RES}bp_seqlevel.tsv"); rows[s] = [r for r in t if r["chr_a"] != r["chr_b"] and r["hic_contact_norm"] != ""]
        A.log(f"mouse {s}: {len(t)} rows, kept {len(rows[s])} inter-chromosomal pairs with contact, dropped {len(t) - len(rows[s])} (same chromosome or no contact value)")
    rho = lambda rr: spearmanr([float(r["jaccard"]) for r in rr], [float(r["hic_contact_norm"]) for r in rr])[0]
    n = {len(rows[s]) for s in STAGES}; A.fact(G, "the same 1,135 inter-chromosomal PHR pairs at every stage", len(n) == 1, src); n = n.pop()
    arms = {s: {r["arm_a"] for r in rows[s]} | {r["arm_b"] for r in rows[s]} for s in STAGES}; ap = {s: {tuple(sorted((r["arm_a"], r["arm_b"]))) for r in rows[s]} for s in STAGES}
    A.fact(G, "the same arms and arm pairs at every stage", all(arms[s] == arms[STAGES[0]] and ap[s] == ap[STAGES[0]] for s in STAGES), src)
    arms, nap = sorted(arms[STAGES[0]]), len(ap[STAGES[0]]); narm = len(arms); rh = [rho(rows[s]) for s in STAGES]
    J = json.loads(A.raw("scripts/hic/mouse_stage_profile_disambiguation.json")); jsrc = "scripts/hic/mouse_stage_profile_disambiguation.json"
    C = J["step_C_referee_test"]["1Mb_20kb"]["per_stage"]; D = J["step_F_dyadic_inference"]["dyadic"]["1Mb_20kb"]; perms, boots = J["inputs"]["permutations"], J["inputs"]["bootstraps"]
    A.fact(G, "the Spearman values recomputed from the tables equal those of the resampling run", all(abs(h - C[s]["rho"]) < 5e-7 and C[s]["n_pairs"] == n and C[s]["n_distinct_arms"] == narm and C[s]["n_arm_pair_blocks"] == nap for s, h in zip(STAGES, rh)), jsrc)
    pv = [C[s]["p_stratified_perm"] for s in STAGES]; pb, pd = pw(max(pv[:3])), sci1(pv[3]); A.fact(G, "the first three permutation p values are equal and at most 10^-4, the diplotene one is larger", len({*pv[:3]}) == 1 and pv[0] <= 1e-4 and pv[3] > pv[0], jsrc)
    fk = lambda xs, d: ", ".join(f"{x:.{d}f}" for x in xs[:-1]) + f" and {xs[-1]:.{d}f}"; f2 = lambda xs: fk(xs, 2); rng = lambda lo, hi: [f"{a:.2f}-{b:.2f}" for a, b in zip(lo, hi)]
    boot = rng([C[s]["boot_ci95_arm"][0] for s in STAGES], [C[s]["boot_ci95_arm"][1] for s in STAGES]); clu = rng([D[s]["dyadic"]["ci95"][0] for s in STAGES], [D[s]["dyadic"]["ci95"][1] for s in STAGES])
    ci = lambda v: ", ".join(v[:-1]) + f" and {v[-1]}"; CI = A.lit("95", CONV)
    ct = J["step_C_referee_test"]["1Mb_20kb"]["adjacent_contrasts"]["pachytene_minus_zygotene"]
    A.fact(G, "the bootstrap interval of the pachytene-minus-zygotene contrast includes zero (zygotene and pachytene are not separated)", not ct["distinguishable"] and ct["boot_ci95"][0] < 0 < ct["boot_ci95"][1], jsrc)
    need(G, P, f"Spearman ρ = {min(rh):.2f} to {max(rh):.2f} over {n:,} inter-chromosomal PHR pairs, p ≤ {sci1(max(pv))} against a permutation null that keeps the between-arm-pair structure", jsrc)
    flank = A.grab(DS + "mouse_sat_per_flank.tsv", r"_parm:\d+-(\d+)\t", int) // 10 ** 6  # all p-arm flanks end at 1,000,000
    need(G, P, f"called PHRs de novo over {flank} Mb flanks", DS + "mouse_sat_per_flank.tsv")
    need(G, P, f"over the {n:,} inter-chromosomal PHR pairs ({flank} Mb flanks, {RES // 1000} kb windows)", src)
    need(G, P, f"We also resampled the {narm} chromosome ends ({boots:,} bootstrap replicates), which gives {CI}% intervals of {ci(boot)} for ρ = {f2(rh)} from leptotene to diplotene (two-way cluster-robust intervals {ci(clu)}), with permutation p ≤ {pb} at the first three stages and p = {pd} at diplotene", jsrc)
    need(G, P, f"with the arm pair as the intersection term ({narm} arms, {nap} arm pairs)", jsrc)
    need(G, P, f"among PHR pairs of the same arm pair ({perms:,} permutations)", jsrc)
    need(G, L, f"We keep pair resolution ({n:,} inter-chromosomal PHR pairs)", src)
    need(G, L, f"over the two arms of each pair ({narm} arms, {nap} arm pairs)", jsrc); need(G, L, f"among PHR pairs of the same arm pair ({perms:,} permutations)", jsrc)
    need(G, L, f"We also bootstrap over the {narm} chromosome ends ({boots:,} replicates), as for the human data", jsrc)
    need(G, L, f"The Spearman ρ is {f2(rh)} at leptotene, zygotene, pachytene and diplotene, with bootstrap {CI}% intervals of {ci(boot)} (two-way cluster-robust intervals {ci(clu)}), and p ≤ {pb} at the first three stages and {pd} at diplotene", jsrc)
    con = J["step_F_dyadic_inference"]["contrasts"]; pz = {w: c["pachytene_minus_zygotene"] for w, c in con.items()}; w0 = f"{flank}Mb_{RES // 1000}kb"; bz = J["summary"][f"adjacent_contrasts_{w0}"]["pachytene_minus_zygotene"]
    sg = lambda v: f"{v:+.3f}"; oth = [pz[w]["b"] for w in pz if w != w0]
    ex = [w for w in pz if w != w0 and (pz[w]["ci95_t_clusters"][1] < 0 or pz[w]["ci95_t_clusters"][0] > 0)]; ex.sort(key=lambda w: (int(w.split("Mb")[0]) if w.endswith("20kb") else 10 + int(w.split("Mb")[0])))
    A.fact(G, "the clustered pachytene-zygotene interval of the headline window excludes zero, the chromosome-end bootstrap includes zero, the other windows change sign and those that exclude zero do so in both directions", pz[w0]["ci95_t_clusters"][1] < 0 and bz["boot_ci95"][0] < 0 < bz["boot_ci95"][1] and min(oth) < 0 < max(oth) and min(pz[w]["b"] for w in ex) < 0 < max(pz[w]["b"] for w in ex), jsrc)
    exs = ", ".join(f"{w.split('Mb')[0]} Mb flanks at {w.split('_')[1].replace('kb', ' kb')} {sg(pz[w]['b'])}" for w in ex)
    need(G, L, f"separates zygotene from pachytene at {RES // 1000} kb in {flank} Mb flanks (pachytene minus zygotene, ρ {sg(pz[w0]['b']).lstrip('+')}, {CI}% interval {sg(pz[w0]['ci95_t_clusters'][0]).lstrip('+')} to {sg(pz[w0]['ci95_t_clusters'][1]).lstrip('+')}, P = {pz[w0]['p_t_clusters']:.3f}), but a bootstrap over the {narm} chromosome ends does not ({sg(bz['boot_ci95'][0]).lstrip('+')} to {sg(bz['boot_ci95'][1])}), and in the other {A.WORD[len(oth)]} combinations of flank and window the clustered difference ranges from {sg(min(oth)).lstrip('+')} to {sg(max(oth))}, and its interval also excludes zero in {A.WORD[len(ex)]} of them, in both directions ({exs})", jsrc)  # Referee #1 major point 7 and Referee #3 major point 5
    A.exempt(P, "C57BL/6", SAMPLE)  # inbred strain name

    # ---- arms of the mouse analysis: 20 p arms (all 19 autosomes and chrX) and 7 q arms --------------------------------------------------
    fa = A.raw(DS + "mouse_unmasked_phr.fa.fai").splitlines(); fm = A.raw(DS + "mouse_satmasked_phr.fa.fai").splitlines()
    ar = lambda fai: {m.group(1) + "_" + m.group(2)[0] for m in (re.search(r"(chr[0-9XY]+)_([pq])arm:", l.split("\t")[0]) for l in fai)}
    A.fact(G, "the arms of the unmasked PHR list are the arms of the per-pair tables", ar(fa) == set(arms), DS + "mouse_unmasked_phr.fa.fai")
    pa, qa = [a for a in arms if a.endswith("_p")], [a for a in arms if a.endswith("_q")]; chrn = lambda a: a.split("_")[0][3:]; key = lambda c: (c == "X", int(c) if c != "X" else 0)
    aut = sorted((chrn(a) for a in pa if chrn(a) != "X"), key=key); A.fact(G, "the p-arm ends are the autosomes in sequence and chrX", "X" in map(chrn, pa) and aut == [str(i) for i in range(1, len(aut) + 1)], DS + "mouse_unmasked_phr.fa.fai")
    qs = sorted((chrn(a) for a in qa), key=key); ql = ", ".join("chr" + c for c in qs[:-1]) + f" and chr{qs[-1]}"
    need(G, P, f"the PHRs lie on the centromere-side ends of all {len(aut)} autosomes and chrX and on the q-arm ends of {ql}", DS + "mouse_unmasked_phr.fa.fai")
    need(G, L, f"Of the {narm} mouse arms with PHRs, {len(pa)} are p-arm ends and {len(qa)} are q-arm ends", DS + "mouse_unmasked_phr.fa.fai")
    need(G, L, f"so the {len(pa)} p-arm flanks are the centromere-side ends", DS + "mouse_unmasked_phr.fa.fai")
    need(G, L, f"They are the ends of all {len(aut)} autosomes and chrX, and the {len(qa)} q-arm ends are those of {ql}", DS + "mouse_unmasked_phr.fa.fai")
    for typ, lab, mx in (("p", "p-arm", "zygotene"), ("q", "q-arm", "diplotene")):  # pairs of two p arms, pairs of two q arms (per-pair Spearman by stage)
        sub = {s: [r for r in rows[s] if r["arm_a"].endswith("_" + typ) and r["arm_b"].endswith("_" + typ)] for s in STAGES}; k = {len(v) for v in sub.values()}; A.fact(G, f"one {typ}-{typ} pair count at every stage", len(k) == 1, src)
        v = [rho(sub[s]) for s in STAGES]; top = STAGES[v.index(max(v))]; A.fact(G, f"the {typ}-{typ} correlation peaks at {mx}", top == mx, src)
        need(G, L, f"Over pairs of two {lab} PHRs " + ("the correlation is" if typ == "p" else "it is") + f" {fk(v, 3)} " + ("from leptotene to diplotene " if typ == "p" else "") + f"(n = {k.pop()}), with its maximum at {top}", src)

    # ---- satellite annotation, masked PHR call, three arm pairs that still share sequence ----------------------------------------------
    sp = A.tsv(DS + "mouse_sat_per_flank.tsv"); sat = {a: (sum(int(r["satellite_bp"]) for r in sp if r["arm"] == a), sum(int(r["length"]) for r in sp if r["arm"] == a)) for a in "pq"}
    rm = DS + "mouse_repeatmasker_head.txt"; rmv, dfam = A.grab(rm, r"RepeatMasker version ([\d.]+)"), A.grab(rm, r"Version\s*:\s*([\d.]+)"); nfl = len(sp)
    pf, qf = 100 * sat["p"][0] / sat["p"][1], 100 * sat["q"][0] / sat["q"][1]; Mb = lambda x: f"{x / 1e6:.2f}"
    for d, w_ in ((P, "we"), (L, "We")): need(G, d, f"{w_} annotated the {nfl} mouse flanks with RepeatMasker {rmv} and the Dfam {dfam} library", rm)
    need(G, P, f"the p-arm flanks are {pf:.1f}% satellite ({Mb(sat['p'][0])} of {Mb(sat['p'][1])} Mb, mostly major and minor satellite, against {qf:.2f}% on q-arms)", DS + "mouse_sat_per_flank.tsv")
    need(G, L, f"satellite covers {pf:.1f}% of the p-arm flank sequence ({Mb(sat['p'][0])} of {Mb(sat['p'][1])} Mb, mostly major satellite GSAT_MM and minor satellite SYNREP_MM) and {qf:.2f}% of the q-arm flank sequence", DS + "mouse_sat_per_flank.tsv")
    need(G, L, f"satellite fraction from Dfam {dfam}", rm)
    M = "scripts/mouse/satmask/"; a0, a1 = len(fa), len(fm); r0, r1 = len(ar(fa)), len(ar(fm))
    spr = A.tsv(M + "sharing_pair_ranks.tsv"); rk = [x for x in spr if x["contact_dir"] == "contact_sat050_maskedphr_v3" and x["stage"] == "leptotene" and x["res_kb"] == str(RES // 1000)]
    sim = {x["arm_pair"]: x["similarity"] for x in spr}; shared = [(int(x["rank"]), x["arm_pair"]) for x in rk]; shared.sort(); nm = lambda p: p.replace("_", "").replace("--", "-")
    A.fact(G, "each arm pair that still shares sequence has one similarity value in every contact table", all(len({x["similarity"] for x in spr if x["arm_pair"] == p}) == 1 for _, p in shared), M + "sharing_pair_ranks.tsv")
    j = [f"{float(sim[p]):.2f}" for _, p in shared]; pr = [nm(p) for _, p in shared]; k3 = len(shared)
    need(G, P, f"when we mask it before calling, {a1} PHRs on {r1} arms remain instead of {a0} on {r0}, and only {A.WORD[k3]} arm pairs still share sequence (Jaccard {j[0]} for {pr[0]}, {j[1]} for {pr[1]} and {j[2]} for {pr[2]})", DS + "mouse_{unmasked,satmasked}_phr.fa.fai, " + M + "sharing_pair_ranks.tsv")
    A.exempt(P, "over the two arms of each pair, with the arm pair as the intersection term", A.EXEMPT[4])
    need(G, P, f"but {A.WORD[k3]} arm pairs are too few to say more", M + "sharing_pair_ranks.tsv"); need(G, L, f"but {A.WORD[k3]} arm pairs cannot resolve stages", M + "sharing_pair_ranks.tsv")
    need(G, L, f"with satellite masked before calling, {a1} PHRs on {r1} arms remain instead of {a0} on {r0}, and only {A.WORD[k3]} arm pairs still share sequence ({pr[0]} with Jaccard {j[0]}, {pr[1]} with {j[1]} and {pr[2]} with {j[2]})", DS + "mouse_{unmasked,satmasked}_phr.fa.fai, " + M + "sharing_pair_ranks.tsv")
    th = sorted({int(x["variant"][-3:]) for x in A.tsv(M + "mantel_all_summary.tsv") if x["variant"].startswith("both")}); tsrc = M + "mantel_all_summary.tsv"
    for d in (P, L): need(G, d, f"With contact bins at least {th[0]}% or {th[1]}% satellite removed", tsrc)
    need(G, P, f"dropping every contact bin at least {th[0]}%, {th[1]}% or {th[2]}% satellite", tsrc)

    # ---- human per-pair intervals (Referee #1 major point 7) ---------------------------------------------------------------------------
    H = "paper_prep/_brainstorming/final33_contact/pair_dependency/human_pair_dependency.tsv"; h = {r["dataset"]: r for r in A.tsv(H)}; f = lambda k, c, fmt: format(float(h[k][c]), fmt)
    hb = A.grab("scripts/hic/human_pair_dependency_test.py", r"PERMS, BOOTS, SEED = \d+, (\d+),", int)
    iv = lambda k: f"{f(k, 'boot_ci95_lo', '.2f')}-{f(k, 'boot_ci95_hi', '.2f')}"
    need(G, L, f"with the same arm resampling and {hb:,} replicates: HG002 Pore-C {f('HG002_PoreC', 'rho', '.3f')} ({CI}% interval {iv('HG002_PoreC')}, {int(h['HG002_PoreC']['pairs']):,} pairs), HG002 Hi-C {f('HG002_HiC', 'rho', '.3f')} ({iv('HG002_HiC')}), CHM13 Hi-C {f('CHM13_HiC', 'rho', '.3f')} ({iv('CHM13_HiC')}, {int(h['CHM13_HiC']['pairs']):,} pairs) and HG002 CiFi {f('HG002_CiFi', 'rho', '.3f')} ({iv('HG002_CiFi')})", H)
    need(G, L, f"(for HG002 Pore-C {f('HG002_PoreC', 'cluster_ci95_lo', '.2f')}-{f('HG002_PoreC', 'cluster_ci95_hi', '.2f')})", H)
    need(G, P, f"pointwise Spearman ρ = {f('HG002_PoreC', 'rho', '.3f')}, n = {int(h['HG002_PoreC']['pairs']):,}, {CI}% interval {iv('HG002_PoreC')} from a bootstrap over chromosome ends), with contact also rising with similarity in CHM13 Hi-C, HG002 Hi-C and HG002 CiFi (ρ = {f('CHM13_HiC', 'rho', '.3f')}, {f('HG002_HiC', 'rho', '.3f')} and {f('HG002_CiFi', 'rho', '.3f')}, intervals {iv('CHM13_HiC')}, {iv('HG002_HiC')} and {iv('HG002_CiFi')}", H)
    maxpairs = {}
    for nm_, path in (("HG002", "data/final33/human_HG002_porec_20000bp_seqlevel.tsv"), ("CHM13", "data/final33/human_CHM13_hic_20000bp_seqlevel.tsv")):
        t = [r for r in A.tsv(path) if r["chr_a"] != r["chr_b"] and r["hic_contact_norm"] != ""]; maxpairs[nm_] = max(Counter(tuple(sorted((r["arm_a"], r["arm_b"]))) for r in t).values())
    need(G, L, f"because an arm pair holds at most {A.WORD[maxpairs['HG002']]} PHR pairs (the two haplotypes of each end) and {A.WORD[maxpairs['CHM13']]} in CHM13, so the permutation leaves almost all similarity in place (null mean {f('HG002_PoreC', 'null_mean', '.3f')} against the observed {f('HG002_PoreC', 'rho', '.3f')} in HG002 Pore-C)", H + " + data/final33/human_{HG002_porec,CHM13_hic}_20000bp_seqlevel.tsv")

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
    bed = [l.split() for l in A.raw("data/chm13.phrs.final.bed").splitlines()]; par = {"chrX_p", "chrX_q", "chrY_p", "chrY_q"}  # acrocentric short arms and pseudoautosomal-region ends are excluded
    kept = [r for r in bed if r[3] not in ACRO | par]; A.log(f"CHM13 PHRs: {len(bed)}, kept {len(kept)} outside the acrocentric short arms and the pseudoautosomal-region ends, dropped {len(bed) - len(kept)}")
    need(G, P, f"The {sum(int(r[2]) - int(r[1]) for r in kept) / 1e6:.2f} Mb of subtelomeric sequence mapped here", "data/chm13.phrs.final.bed")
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
    need(G, P, f"in {BIN} kb windows the most similar copy lies on the other arm in {pc(share['C15'][0])}% of cases in PAR1 and on another arm in {pc(share['C7'][0])}% on the acrocentric short arms ({pc(share['C15'][1])}% and {pc(share['C7'][1])}% expected if the arm made no difference), against at most {pc(max(v[0] for v in rest))}% in the {A.WORD[len(rest)]} other communities of {A.lit('two', CONV)} or more arms outside the pseudoautosomal regions ({pc(min(v[1] for v in rest))} to {pc(max(v[1] for v in rest))}% expected)", SPF)
    sim = A.tsv(SIM); A.fact(G, "in the two-locus simulation the depth within a locus stays within 1% of its value at every exchange rate, and the depth between loci falls to it", all(abs(float(r["same_locus"]) / 2 - 1) < .01 for r in sim) and [float(r["different_loci"]) for r in sim] == sorted((float(r["different_loci"]) for r in sim), reverse=True) and float(sim[-1]["different_loci"]) / float(sim[-1]["same_locus"]) < 1.01, SIM)
    need(G, P, f"In simulations, exchange between {A.lit('two', CONV)} loci lowers the depth between them towards the depth within each, which does not change", SIM)
    SM = A.grab("scripts/ci/single_pool/two_locus_sim.py", r"n=(\d+)", int); MA, MN = A.grab(SPY, r"ok = m \+ x >= (\d+)", int) // 1000, A.grab(SPY, r"s\.sum\(\) < (\d+)", int)
    need(G, P, f"For every flank and for every {BIN} kb bin from the telomere we compared the flank with every other flank of its community that had at least {MA} kb aligned in the bin (at least {A.WORD[MN]} flanks on the same arm and {A.WORD[MN]} on other arms)", SPY)
    need(G, P, f"{SM:,} pairs of copies at {A.lit('two', CONV)} loci of equal size that exchange copies at a scaled rate 4Nm from {sim[0]['4Nm']} to {sim[-1]['4Nm']}", SIM)
    res = [c for c in ti if ti[c]["tier"] == "residual"]; coh = max((c for c in ti if c not in res), key=lambda c: float(ti[c]["ratio"])); A.fact(G, "one residual pairing, and C6 is the least cohesive of the other communities", res == ["C4"] and coh == "C6" and len(ti["C4"]["arms"].split(",")) == 2, tsrc2)
    TB = "data/audit_sources/terra/telomere_profile_arm_pairs.both.tsv"; tb = next(r for r in A.tsv(TB) if r["paralogous_divergence_beyond_10kb"] == "all"); TCUT = A.grab("scripts/ci/telomere_profile_arm_pairs.py", r'\["0-(\d+)"\] if hi <= ', int)
    need(G, P, f"the average block's common ancestor is {Rav:.1f} times older than that of two alleles, the sequence beyond {TCUT} kb of the telomere {float(tb["ratio_median_beyond_10kb"]):.1f} times, the terminal {TCUT} kb {float(tb["ratio_median_within_10kb"]):.1f} times, and where mixing is complete R = {A.lit('1', CONV)}", dsrc + " + " + TB)
    A.exempt(P, "Mixing relative to complete mixing follows as 1/(R-1)", CONV)
    need(G, P, f"running from {1 / (round(float(tb['ratio_median_within_10kb']), 2) - 1):.2f} in the terminal {TCUT} kb to {1 / (float(ti[coh]['ratio']) - 1):.2f} in the least cohesive community ({coh}, whereas {res[0]} is a residual pairing", csrc + " + " + tsrc2)
    tg = A.tsv("scripts/ci/terra_tip_tss.tsv"); tip = {r["arm"] for r in tg}; ddx = sum(r["gene"].startswith("DDX11L") for r in tg); tk = A.grab("scripts/ci/terra_tip_summary.py", r"0 <= d <= (\d+)", int) // 1000
    r6 = {a: st.median(x[2] for x in b if x[0] >= 6 and x[2] is not None) for a, b in cv.items() if not a.startswith("chrY") and any(x[0] >= 6 and x[2] is not None for x in b)}
    pm = mannwhitneyu([v for a, v in r6.items() if a in tip], [v for a, v in r6.items() if a not in tip], alternative="two-sided").pvalue
    A.fact(G, "the tip-gene test recomputed from the curves equals the stored final result", f"{pm:.3f}" == A.grab("scripts/ci/terra_tip_summary.tsv", r"^tipgene_mwu\tfinal\t.*\tp\t([\d.]+)\t", str), "scripts/ci/terra_tip_summary.tsv")
    need(G, P, f"starting within {tk} kb of its telomere-proximal end in CHM13, most often a DDX11L pseudogene ({ddx} of {len(tg)} genes), is not associated with how homogenized that arm is (p = {pm:.2f})", "scripts/ci/terra_tip_tss.tsv + " + csrc)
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
