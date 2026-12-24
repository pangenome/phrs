"""Audit group "homogenization": allelic against paralogous divergence, community tiers, ratio against distance from the telomere,
duplicon copy trees, exchange regimes, gene-conversion scans and their checks (paper: Results "Non-homologous ends are homogenized",
Methods "Tests of homogenization", legends of Fig. 4, ED4, ED5, ED6 and the two Extended Data tables; letter: Referee #1 Major point 1).
Sources are the final-set outputs of scripts/final33_reruns (copies in data/audit_sources/homogenization/, made by
scripts/ci/audit_groups/make_homogenization_sources.py, with MANIFEST.tsv) and the committed checks in paper_prep/_brainstorming/final33_*."""
import ast, hashlib, json, math, re, statistics as st
from collections import defaultdict


def one_founder(A, G, D, real):
    """what one founding copy per arm predicts for the 2 kb scan (scripts/conversion/one_founder_tests.py), positions closer in both directions, and transfers in the copy trees"""
    import re
    need, fact, W, P, L = (lambda d, ph, src: A.need(G, d, ph, src)), (lambda what, ok, src: A.fact(G, what, ok, src)), A.WORD, A.PAPER, A.LETTER; S = "scripts/conversion/one_founder_tests.py"; special = A.grab(S, r"SPECIAL = \((.*?)\)", str).replace('"', "").split(", ")
    H, V, T = D + "one_founder_share.tsv", D + "one_founder_pairs.tsv.xz", D + "copy_tree_transfers.tsv"; com = {r["ChromArm"].replace("_p", "_parm").replace("_q", "_qarm"): r["Community"] for r in A.tsv("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")}
    sh = [r for r in A.tsv(H) if r["community"] not in special]; n = sum(int(r["bins"]) for r in sh); obs = sum(int(r["converted"]) for r in sh) / n; every, half = (sum(int(r["bins"]) * float(r[f"predicted_percent_source_of_{k}"]) for r in sh) / n for k in ("every_copy", "half"))
    fact("the positions of the prediction hold the converted bins of the final scan", abs(sum(int(r["converted"]) for r in A.tsv(H)) - real[0]) <= 0.001 * real[0], H)
    ps = [r for r in A.tsv(V) if com[r["arm"]] not in special and com[r["other"]] not in special]; f, b = ([r[k] == "1" for r in ps] for k in ("arm_closer_to_other", "other_closer_to_arm")); some = sum(x or y for x, y in zip(f, b)); two = [r for r, x, y in zip(ps, f, b) if x and y]
    sim, both = sum(int(r["simulated_bins"]) for r in ps), sum(int(r["simulated_both"]) for r in ps); fact("no simulated bin has haplotypes of both arms closer to the other arm", both == 0, V); np_ = len({(r["arm"], r["other"]) for r in two})
    tr = next(r for r in A.tsv(T) if r["family"] == "WASH"); reps, reps2 = A.grab(S, r"sys.argv\[5:7\] or \((\d+),", int), A.grab(S, r"sys.argv\[5:7\] or \(\d+, (\d+)\)", int); fact("simulated bins per position", all(int(r["simulated_bins"]) == reps2 for r in ps), V)
    TW = "scripts/conversion/two_way_scan.py"; BK = A.grab(TW, r"BIN = (\d+)", int) // 1000; TH = A.grab(TW, r">= (0\.\d+) - 1e-12", float)
    for d, ph in ((P, "does this in one of the two arms only"), (L, "does this in one of the two arms only"), (P, "more recent than the ancestor of the two arms"), (P, "bins of two arms through their aligned copies")): A.exempt(d, ph, "definition or convention")
    for d in (P, L):
        need(d, f"the rule of the scan calls up to {every:.1f}% of the bins that have a paralogous arm converted, against {obs * 100:.1f}% in the data, outside the acrocentric short arms and the pseudoautosomal regions", H)
        need(d, f"in both in none of {sim:,} simulated bins", V)
        need(d, f"haplotypes of at least one arm are closer to the other arm in {some:,} pairs of matched {BK} kb bins, and haplotypes of both arms are in {len(two):,} of them, from {np_} pairs of arms", V)
        need(d, f"The copy tree of WASH agrees: it needs at least {tr['fewest_transfers']} transfers between arms, against {tr['one_copy_per_arm']} with one copy per arm", T)
    nh40 = A.grab(S, r"L, REPS, (\d+)\)", int); need(P, f"neutral genealogies of {BK} kb bins ({nh40} haplotypes, {reps:,} replicates for each arm and distance from the telomere)", S)
    need(P, f"({half:.1f}% when it is the source of half)", H)
    q = A.grab(S, r"def positions\(C, com, q=([\d.]+)\)", float); m = A.grab(S, r"v\[1\] >= max\((\d+), q", int); nh = A.grab(S, r'"pair", L, REPS2, (\d+)', int)
    need(P, f"we matched the {BK} kb bins of", TW)
    need(P, f"at least {W[m]} and at least {q * 100:g}% of its haplotypes are closer to the other arm by at least {TH * 100:g}%, and simulated {nh} haplotypes per arm for each of the {len(ps):,} pairs of bins ({reps2} replicates)", S + " + " + V)
    UB = D + "unique_bins.tsv.xz"; ub = {(r["arm"], r["telomere_bin"]): r for r in A.tsv(UB)}; UK, UF = "unique90", (19, 20); ok = lambda r: all(UF[1] * int(u[UK]) >= UF[0] * int(u["windows"]) for u in (ub[r["arm"], r["telomere_bin"]], ub[r["other"], r["other_bin"]]))
    fact("the uniqueness table holds all final windows", max(sum(int(r["windows"]) for r in ub.values() if r["telomere_bin"] == b) for b in ("10", "100")) == len(A.raw(D + "keep18794.txt.xz").split()), UB)
    us = [r for r in ps if ok(r)]; ut = [r for r in us if r["arm_closer_to_other"] == "1" == r["other_closer_to_arm"]]; uo = sum(r["arm_closer_to_other"] == "1" or r["other_closer_to_arm"] == "1" for r in us)
    need(P, f"where at least {UK[6:]}% of the {A.grab("scripts/conversion/unique_bins.py", r"K, BIN = (\d+),", int)}-mers of the bin occur once in the flank, in at least {100 * UF[0] // UF[1]}% of the flanks of both arms, haplotypes of at least one arm are closer to the other arm in {uo:,} pairs of bins, and haplotypes of both arms are in {len(ut)} of them, from {len({(r['arm'], r['other']) for r in ut})} pairs of arms", UB + " + " + V)
    # tracts: runs kept, donor arms, planted segments
    lg = D + "all.log"; na_, ne_ = A.grab(lg, r"windows, (\d+) tracts", int), A.grab(lg, r"tracts, (\d+) embedded", int); need(P, f"({ne_:,} of {na_:,} runs)", lg)
    TD = D + "tract_donors.tsv.xz"; don = {(r["target"], r["start"]): r["arms"].split(",") for r in A.tsv(TD)}; tt = A.tsv(D + "all.tracts.tsv.xz"); fact("tract_donors has one row per tract", len(don) == len(tt) and all((t["target"], t["start"]) in don for t in tt), TD)
    by = {}
    for t in tt:
        if t["community"] not in special: by.setdefault(t["arm"], []).append((don[t["target"], t["start"]], int(t["d0"]), int(t["d1"])))
    loc = {}
    for a, v in by.items():
        left = v
        while left:
            c = {}
            for x in left:
                for y in x[0]: c[y] = c.get(y, 0) + 1
            y = min(c, key=lambda k: (-c[k], k)); e = -1
            for _, s0, s1 in sorted((x for x in left if y in x[0]), key=lambda x: x[1:]): loc[a, y] = loc.get((a, y), 0) + (s0 > e); e = max(e, s1)
            left = [x for x in left if y not in x[0]]
    need(P, f"{sum(x > 1 for x in loc.values())} of {len(loc)} pairs of recipient and donor arm still carry two or more positions", TD)
    U = D + "planted_tracts.tsv"; pl = A.tsv(U); fr = [r for r in pl if r["before"] == "0"]; arm = lambda r: re.match(r"(chr\w+?_[pq]arm)_from_", r["window"]).group(1); out, ins = [r for r in fr if com[arm(r)] not in special], [r for r in fr if com[arm(r)] in special]
    cnt = {k: sum(int(r["length"]) == 1000 * k for r in pl) for k in sorted({int(r["length"]) // 1000 for r in pl})}; last = max(cnt); fact("one planted segment has the largest size", cnt[last] == 1, U)
    need(P, f"We planted {len(pl)} segments of another arm ({', '.join(f'{v} of {k} kb' for k, v in cnt.items() if k != last)} and one of {last} kb) into {len({r['window'] for r in pl})} flanks", U)
    TK = "scripts/conversion/plant_final.tasks.tsv"; tk = [tuple(l.split()[:2]) for l in A.raw(TK).splitlines()]; pa = set(tk); rank = {}
    for t in tt: rank[t["arm"], t["paralog_arm"]] = rank.get((t["arm"], t["paralog_arm"]), 0) + 1
    top = sorted(rank, key=lambda k: -rank[k]); need(P, f"{W[len(tk) // len(pa)]} for each of {len(pa)} of the {max(top.index(x) for x in pa) + 1} pairs of arms with the most tracts", TK); fact("every planted pair of arms has the same number of flanks", all(tk.count(x) == len(tk) // len(pa) for x in pa), TK)
    need(P, f"Each segment differs from the sequence it replaced at {min(float(f"{int(r['subst']) / int(r['length']):.3f}") for r in pl) * 100:.1f}% of the bases or more", U)
    hit = lambda v, k="any_donor": sum(r[k] == "1" for r in v); by_len = [(k, [r for r in out if int(r["length"]) == 1000 * k]) for k in cnt if k != last]; fact("no segment of the largest size at a free place", sum(len(v) for _, v in by_len) == len(out), U)
    need(P, f"At the {len(fr)} places without converted bins before planting, the scan finds converted bins at {hit(out)} of {len(out)} segments outside C7, C14 and C15 ({', '.join(f'{hit(v)} of {len(v)} of {k} kb' for k, v in by_len[:-1])} and {hit(by_len[-1][1])} of {len(by_len[-1][1])} of {by_len[-1][0]} kb, {hit(out, 'found')} with the planted donor arm), and at {hit(ins)} of {len(ins)} in them", U)
    need(P, f"(for WASH, {tr['fewest_transfers_no_collapse']} without collapsing and {tr['fewest_transfers_collapsed_below_6']} after collapsing branches shorter than {W[A.grab('scripts/conversion/copy_tree_transfers.py', r'collapsed_below_([0-9]+)', int)]})", T)


def run(A):
    G, D, P, L = "homogenization", "data/audit_sources/homogenization/", A.PAPER, A.LETTER
    W, E = A.WORD, A.EXEMPT
    need = lambda d, ph, src: A.need(G, d, ph, src)
    fact = lambda what, ok, src: A.fact(G, what, ok, src)
    pct = lambda x, f=".2f": f"{x * 100:{f}}%"
    arm_name = lambda a: a.replace("chr", "").replace("_parm", "p").replace("_qarm", "q").replace("_p", "p").replace("_q", "q")
    chnum = lambda a: (int(re.sub(r"\D", "", a.split("_")[0]) or 99), a)  # chr7_p before chr12_p, X and Y last
    FIG4, ED4, ED6 = ("paper_prep/figures/fig5_concerted/figure_fig5_concerted.py", "paper_prep/figures/ed5_paralog_allelic/figure_ed5_paralog_allelic.py",
                      "paper_prep/figures/ed6_telomere_profile/figure_ed6_telomere_profile.py")
    HET, DUP, ACRO = D + "hprc_het.json.xz", D + "duplicon_monophyly_pangenome.json.xz", "scripts/cladistics/duplicon_monophyly.json"

    # ---- assemblies behind the 18,794 windows (keep18794.txt, the final flank list)
    win = A.raw(D + "keep18794.txt.xz").split(); haps = {"#".join(w.split("#")[:2]) for w in win}; kept_set = set(win)
    n_win, n_asm = len(win), len(haps); n_hap = sum(not h.startswith("CHM13#") for h in haps); n_ind = len({h.split("#")[0] for h in haps} - {"CHM13"})
    for d in (P,):
        need(d, f"The dataset comprised {n_hap} haplotype-resolved HPRCv2 assemblies from {n_ind} individuals plus CHM13v2.0, for {n_asm} near-complete assemblies", D + "keep18794.txt.xz")

    # ---- allelic and paralogous divergence (hprc_het.json, final33_reruns/final/divergence)
    het = json.loads(A.raw(HET)); sm = het["summary"]; cl = sm["classes"]; MU = sm["mu"]
    fact("hprc_het.json covers the final windows", sm["n_files"] == n_win, HET)
    al, pa, intra = (cl[k]["d_sub_median_record"] for k in ("allelic_between_indiv", "paralog_inter_chrom", "paralog_intra_chrom")); nw = f"{sm['n_files']:,}"

    def hist_median(parts):  # median of the weighted histograms, as median_of() of the ED4 script
        pts = sorted((i / b, w) for h, b in parts for i, w in enumerate(h) if w); tot = sum(w for _, w in pts); run_ = 0
        for x, w in pts:
            run_ += w
            if run_ >= 0.5 * tot: return x
    bpu = lambda k: cl[k]["hist_bins_per_unit"]
    al_h = hist_median([(cl[k]["hist"], bpu(k)) for k in ("allelic_between_indiv", "allelic_within_indiv")]); intra_h = hist_median([(cl["paralog_intra_chrom"]["hist"], bpu("paralog_intra_chrom"))])
    pa_h = hist_median([(cl["paralog_inter_chrom"]["hist"], bpu("paralog_inter_chrom"))])
    fact("histogram medians (ED4a) equal the record medians of the summary (Fig. 4b) at the printed precision", (round(al_h, 4), round(intra_h, 4), round(pa_h, 4)) == (al, intra, pa), HET)
    need(P, f"all-against-all alignment of the {nw} telomere-anchored windows", HET); need(L, f"all-against-all alignment of the {nw} telomere-anchored windows", HET)
    need(P, f"Paralogous copies are {W[round(pa / al)]} times more divergent overall (median {pct(pa)} against {pct(al)}", HET)
    need(L, f"Paralogous copies are {pct(pa)} divergent against {pct(al)} for allelic copies (medians)", HET)
    # ---- false calls of the 2 kb bin scan on the no-exchange simulations (scripts/conversion/sim_scan_summary.sh)
    SS, SD = D + "sim_scan_summary.tsv", D + "sim_scan_divergence.tsv"; ss = A.tsv(SS); sdv = [r for r in A.tsv(SD) if r["scenario"] == "uniform"]
    tot = defaultdict(lambda: [0, 0]); reps = defaultdict(set)
    for r in ss: k = (r["scenario"], r["paralog_target"]); tot[k][0] += int(r["converted_with_paralog_arm"]); tot[k][1] += int(r["scored_with_paralog_arm"]); reps[k].add(r["seed"])
    real = tot[("data", "NA")]; nul = [v for k, v in tot.items() if k[0] == "uniform"]; nrep = {len(v) for k, v in reps.items() if k[0] == "uniform"}
    fact("each no-exchange setting has the same number of replicates", len(nrep) == 1, SS); nrep = nrep.pop()
    npair = {len({r["pair"] for r in sdv if (r["paralog_target"], r["seed"]) == k}) for k in {(r["paralog_target"], r["seed"]) for r in sdv}}
    fact("every simulated replicate logs the same number of pairs of arms", len(npair) == 1, SD); npair = npair.pop()
    fact("the scan script of the simulations and of the final scan is the script of the repository (md5)", hashlib.md5((A.ROOT / "scripts/conversion/conversion_scan.py").read_bytes()).hexdigest() in A.raw(D + "sim_scan_scripts.md5"), D + "sim_scan_scripts.md5")
    need(P, f"the scan calls {pct(min(c / s for c, s in nul))} to {pct(max(c / s for c, s in nul))} of the bins that have a paralogous arm converted, against {pct(real[0] / real[1])} in the data", SS)
    one_founder(A, G, D, real)
    al_, pa_ = [r["allelic_pct"] for r in sdv], [r["paralogous_pct"] for r in sdv]; al_, pa_ = sorted(al_, key=float), sorted(pa_, key=float); al_, pa_ = [al_[0], al_[-1]], [pa_[0], pa_[-1]]
    from decimal import Decimal, ROUND_HALF_UP; h2 = lambda x: str(Decimal(x).quantize(Decimal("0.01"), ROUND_HALF_UP))  # logged with three decimals, rounded half up
    nhap = A.grab("scripts/conversion/sim_scan_array.sbatch", r"; PAIRS=\d+; N=(\d+)$", int); fact("the simulation job uses as many pairs of arms as the logs", A.grab("scripts/conversion/sim_scan_array.sbatch", r"; PAIRS=(\d+); N=\d+$", int) == npair, "scripts/conversion/sim_scan_array.sbatch")
    need(P, f"({nrep} replicates of {npair} pairs of arms with {nhap} haplotypes each, uniform mutation rate, allelic divergence {h2(al_[0])} to {h2(al_[1])}% and paralogous divergence {h2(pa_[0])} to {h2(pa_[1])}%)", SD + " + scripts/conversion/sim_scan_array.sbatch")
    need(P, f"homologous copies of an arm (allelic, median {pct(al)}) and copies on different chromosomes (paralogous, median {pct(pa)})", HET)
    need(P, f"for homologous copies of the same arm (allelic, median {pct(al_h)}), copies on the other arm of the same chromosome ({pct(intra_h)}) and copies on different chromosomes ({pct(pa_h)})", HET)
    mn = A.grab("scripts/ci/hprc_heterolog_divergence.py", r"if mx < (\d{4}):", int) / 1000
    need(P, f"alignment records of at least {mn:g} kb), weighted by aligned base pairs", HET); need(P, f"over records with at least {mn:g} kb aligned", HET)
    need(P, f"alignment records with at least {mn:g} kb of aligned positions", HET)

    # ---- partition and community tiers (community_tiers.py definitions, 754-seed partition)
    comm = {r["ChromArm"]: r["Community"] for r in A.tsv("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")}
    cnames = sorted(set(comm.values()), key=lambda z: int(z[1:])); K = len(cnames); members = {c: sorted((a for a, v in comm.items() if v == c), key=chnum) for c in cnames}
    pairs = het["pairs"]; ale = {p["arm_a"]: float(p["d_median_record"]) for p in pairs if p["arm_a"] == p["arm_b"]}; ch = lambda a: a.rsplit("_", 1)[0]
    inter = [p for p in pairs if p["arm_a"] != p["arm_b"] and ch(p["arm_a"]) != ch(p["arm_b"])]; tier = {}
    for c in cnames:
        ia = [float(p["d_median_record"]) for p in inter if comm.get(p["arm_a"]) == c == comm.get(p["arm_b"])]
        oa = [float(p["d_median_record"]) for p in inter if (comm.get(p["arm_a"]) == c) != (comm.get(p["arm_b"]) == c)]; a_ = [ale[a] for a in members[c] if a in ale]
        if not ia or not a_: continue
        m, i, o = st.median(a_), st.median(ia), st.median(oa); tier[c] = dict(arms=members[c], allelic=round(m * 100, 4), internal=round(i * 100, 4), ratio=round(i / m, 2), outside=round(o * 100, 4), out_ratio=round(o / m, 2), n_int=len(ia))
    TS = D + "tiers.final.tsv"; ref = {r["community"]: r for r in A.tsv(TS)}
    fact("our tier table equals the final33_reruns tiers.final.tsv (allelic, internal, ratio, outside, outside ratio of every community)", set(ref) == set(tier) and all(
        (float(ref[c]["member_allelic_pct"]), float(ref[c]["internal_paralog_pct"]), float(ref[c]["ratio"]), float(ref[c]["outside_paralog_pct"]), float(ref[c]["outside_ratio"])) ==
        (t["allelic"], t["internal"], t["ratio"], t["outside"], t["out_ratio"]) for c, t in tier.items()), TS)
    acro_c, par1_c, par2_c = comm["chr13_p"], comm["chrX_p"], comm["chrX_q"]; R = lambda c: tier[c]["ratio"]
    need(P, f"For each of the {len(tier)} Leiden communities with two or more arms, median divergence among member arms divided by the median allelic divergence of those arms", D + "tiers.final.tsv")
    for c in tier:  # Extended Data Table 1, row by row (bold marks the three known exchange systems)
        t = tier[c]; b = "\\textbf" if c in (acro_c, par1_c, par2_c) else ""
        need(P, f"& {t['allelic']:.3f} & {t['internal']:.3f} & {b}{t['ratio']:.2f} & {t['outside']:.3f} & {t['out_ratio']:.2f} \\\\", TS)
        row = re.search(rf"{c} & ([^&]*) &", A.TEXT[P][A.TEXT[P].index("§Legend: Three regimes of inter-arm exchange"):]); fact(f"the arms listed for {c} in Extended Data Table 1 are its members", row and sorted(row.group(1).replace(" ", "").split(",")) == sorted(arm_name(a) for a in members[c]), TS)
    need(P, f"For each Leiden (k={K}) community with at least two arms", D + "tiers.final.tsv")
    cohesive, middle, far = ("C1", "C3", "C8", "C11"), ("C2", "C5", "C6", "C12"), "C4"
    fact("tiers are ordered: cohesive ratios below the next group below the residual pairing", max(R(c) for c in cohesive) < min(R(c) for c in middle) < R(far), TS)
    rng = lambda cs, f: f"{f.format(min(R(c) for c in cs))} to {f.format(max(R(c) for c in cs))}"
    lab = f"complete mixing (ratio {R(acro_c):.1f}), cohesive ({rng(cohesive, '{:.1f}')}) and facultative ({rng(middle, '{:.1f}')})"
    need(P, f"labels {lab}", TS)
    need(P, f"Copies on different chromosomes are {W[round(pa / al)]} times more divergent than alleles (median {pct(pa)} against {pct(al)}), but as similar as alleles in the acrocentric short arms and PAR1", HET); fact("the abstract ratio 1 of the acrocentric short arms and PAR1 is the Results ratio", f"{R(acro_c):.1f}" == "1.0", HET)
    need(P, f"as similar as alleles in the acrocentric short arms and PAR1 (ratio {R(acro_c):.1f}), {R(par2_c):g} times more divergent in PAR2, {rng(cohesive, '{:.1f}')} times in C1, C3, C11 and C8, "
         f"{rng(middle, '{:.1f}')} times in C12, C5, C2 and C6, and {R(far):.0f} times in C4, a residual pairing of {W[len(tier[far]['arms'])]} arms", TS)
    need(L, f"The ratio of the two is {R(acro_c):.1f} in the acrocentric short arms and PAR1, {rng(cohesive, '{:.1f}')} in communities C1, C3, C11 and C8, {R(par2_c):g} in PAR2, "
         f"{rng(middle, '{:.1f}')} in C12, C5, C2 and C6, and {R(far):.0f} in C4, a residual pairing of {W[len(tier[far]['arms'])]} arms", TS)
    need(P, f"C4 ({R(far):.1f}) is a residual pairing", TS)
    fact("the ratio of the acrocentric short arms and PAR1 are both 1.0", R(acro_c) == R(par1_c) == 1.0, TS)
    c5 = tier["C5"]; need(P, f"C5 is not either ({c5['internal']:g}% inside against {c5['outside']:g}% outside)", TS)
    # C4 shares almost no near-identical sequence: fraction of its aligned bases at >= 99.5% identity
    c4p = [p for p in pairs if comm.get(p["arm_a"]) == far == comm.get(p["arm_b"]) and p["arm_a"] != p["arm_b"]]; fact("C4 has one internal pair", len(c4p) == 1, HET)
    thr = 100 - 100 * A.grab("scripts/ci/hprc_heterolog_divergence.py", r"if d <= ([\d.]+):", float)
    need(P, f"C4 pairs two arms that share almost no near-identical sequence ({pct(float(c4p[0]['frac_at_99.5pct']), '.1f')} of aligned bases at \\geq {thr:g}% identity)", HET)

    # ---- Extended Data Fig. 4: pooled divergence of arm pairs inside and outside each community, and the closest partner of each end
    MINPAIRS, MINOUT = A.grab(ED4, r"if len\(ia\) >= (\d+) and len\(ob\) >= \d+:", int), A.grab(ED4, r"if len\(ia\) >= \d+ and len\(ob\) >= (\d+):", int)
    pp = [{**p, "d_sub": float(p["d_sub"])} for p in pairs if p["arm_a"] != p["arm_b"]]; coh = []
    for c in cnames:
        mem = set(members[c]); ia = [p["d_sub"] for p in pp if p["arm_a"] in mem and p["arm_b"] in mem]; ob = [p["d_sub"] for p in pp if (p["arm_a"] in mem) != (p["arm_b"] in mem)]
        if len(ia) >= MINPAIRS and len(ob) >= MINOUT: coh.append((st.median(ia) / st.median(ob), c))
    coh.sort(); below = [x for x in coh if x[0] < 1]; above = [x for x in coh if x[0] >= 1]
    MINARMS = MINPAIRS  # a community of k arms has k(k-1)/2 pairs at most, three pairs need three arms, checked next
    fact("the communities of ED4c are those with at least three arms (three pairs)", sorted(c for _, c in coh) == sorted(c for c in cnames if len(members[c]) >= MINARMS) and MINPAIRS == 3, HET)
    fact("the one community without cohesion in ED4c is the acrocentric one", [c for _, c in above] == [acro_c], HET)
    need(P, f"in {W[len(below)]} of the {W[len(coh)]} communities with {W[MINARMS]} or more arms member arms are also less divergent from each other than from arms outside the community "
         f"(ratio {below[0][0]:.2f} in {below[0][1]} to {below[-1][0]:.2f} in {below[-1][1]}), and in the acrocentric short arms of {acro_c} they are not ({above[0][0]:.2f},", HET)
    need(P, f"For each of the {W[len(coh)]} communities with at least {W[MINARMS]} arms", HET)
    hid = {len(members[c]) for c in cnames if c not in {c_ for _, c_ in coh}}; fact("the communities that ED4c does not show have one arm (no pair) or two arms (a single pair)", len(hid - {1}) == 1 and math.comb(min(hid - {1}), 2) == 1 and hid <= {1, 2}, HET)
    need(P, f"Communities with {W[min(hid - {1})]} arms have a single member pair and are not shown", HET)
    A.exempt(P, "or in two different communities of each pair's median record divergence", E[4])
    best = {}
    for p in pp:
        if ch(p["arm_a"]) == ch(p["arm_b"]) or p["d_median_record"] != p["d_median_record"]: continue
        for e1, e2 in ((p["arm_a"], p["arm_b"]), (p["arm_b"], p["arm_a"])):
            if e1 not in best or float(p["d_median_record"]) < best[e1]: best[e1] = float(p["d_median_record"])
    need(P, f"For each of {len(best)} chromosome ends", HET); need(P, f"Solid line, per-end median ({pct(st.median(best.values()))})", HET); need(P, f"Dotted line, allelic median ({pct(al_h)})", HET)
    allends = {f"chr{c}_{x}" for c in list(range(1, 23)) + ["X", "Y"] for x in "pq"}; nophr = sorted(allends - set(comm), key=chnum); left = sorted(allends - set(best), key=chnum)
    fact("2p, 5p and 8q are not among the signal-bearing arms of the 754-seed partition", {"chr2_p", "chr5_p", "chr8_q"} <= set(nophr), HET)
    fact("the ends left out of the plotted ends of ED4d (no partner on another chromosome) are 3p, 11q, 14q and 18q, as its legend says", left == ["chr3_p", "chr11_q", "chr14_q", "chr18_q"] and "(3p, 11q, 14q and 18q have no such partner)" in A.plain(A.PAPER), HET)
    sh = lambda x: x.removeprefix("chr").replace("_", ""); need(P, f"For each of {len(best)} chromosome ends ({', '.join(sh(x) for x in left[:-1])} and {sh(left[-1])} have no such partner)", HET)

    # ---- distance from the telomere (telomere_end_curves.json, per-arm table)
    MT = {r["key"]: r["value"] for r in A.tsv(D + "telomere_end_curves.meta.tsv")}; CS = D + "telomere_end_curves.arms.tsv.xz"; MASK = float(MT["mask_kb"]); edges = [float(x) for x in MT["edges_kb"].split()]
    arms = defaultdict(list)
    for r in A.tsv(CS): arms[r["arm"]].append((float(r["from_kb"]), float(r["to_kb"]), None if r["ratio"] == "NA" else float(r["ratio"])))
    fact("the curves cover the final windows", int(MT["n_files"]) == n_win, D + "telomere_end_curves.meta.tsv")
    minarms = A.grab("scripts/final33_reruns/final33_numbers.py", r"if len\(v\) >= (\d+): curve\[", int)  # Fig. 4c no longer draws this per-arm curve (it is in Extended Data Fig. 6 and the letter)
    bins = sorted({(f, t) for rr in arms.values() for f, t, _ in rr if f >= MASK}); curve = {}
    for f, t in bins:
        v = [x[2] for rr in arms.values() for x in rr if x[2] and x[0] == f]
        if len(v) >= minarms: curve[(f, t)] = st.median(v)
    TIP = A.grab("scripts/final33_reruns/final33_numbers.py", r"if hi <= (\d+)\]", int); tip = [(b, m) for b, m in curve.items() if b[1] <= TIP]; last = max(curve)
    fine = max(e for e in edges if e <= 50); step = edges[1] - edges[0]
    need(P, f"({step:g} kb bins to {fine:g} kb, coarser beyond)", CS)

    # ---- exchange regimes (Extended Data Table 2)
    T0 = al / (2 * MU); mant = MU / 10 ** math.floor(math.log10(MU)); ex = math.floor(math.log10(MU)); regs = {}
    for lo_, hi_ in ((6, 10), (20, 100), (200, 500)):
        per = [st.median(v) for v in ([x[2] for x in rr if x[2] and x[0] >= lo_ and x[1] <= hi_] for rr in arms.values()) if v]; regs[(lo_, hi_)] = round(st.median(per), 2)
    Ravg = round(pa / al, 2); cohes = max((c for c in tier if c != far), key=R)
    TCUT = A.grab("scripts/ci/telomere_profile_arm_pairs.py", r'\["0-(\d+)"\] if hi <= ', int); Tm = lambda r: f"{round(r * T0):,}"
    rows = [("Average block (length-weighted)", None)]; TB = "data/audit_sources/terra/telomere_profile_arm_pairs.both.tsv"; tb = next(r for r in A.tsv(TB) if r["paralogous_divergence_beyond_10kb"] == "all")
    for nm, col in (("Within", "ratio_median_within_10kb"), ("Beyond", "ratio_median_beyond_10kb")):
        r = round(float(tb[col]), 2); need(P, f"{nm} {TCUT} kb of the telomere & {r:.2f} & {Tm(r)} \\\\", TB)
    need(P, f"The rows within and beyond {TCUT} kb of the telomere are medians over pairs of arms", TB)
    for nm, k in rows:
        r = Ravg if k is None else regs[k]; lab = nm if k is None else f"{nm} ({k[0]}-{k[1]} kb)"
        need(P, f"{lab} & {r:.2f} & {Tm(r)} \\\\", CS)
    need(P, f"Least cohesive community ({cohes}) & {R(cohes):.2f} & {Tm(R(cohes))} \\\\", TS)
    need(P, f"Complete mixing (acrocentric short arms, PAR1) & {R(acro_c):.2f} & as alleles", TS)
    fact("complete-mixing rows: the acrocentric short arms and PAR1 have the same ratio", R(acro_c) == R(par1_c), TS)
    a1, a2 = tier[par1_c]["allelic"] / 100, tier[acro_c]["allelic"] / 100
    need(P, f"(about {round(a1 / (2 * MU), -3):,.0f} generations in PAR1 and {round(a2 / (2 * MU), -3):,.0f} on the acrocentric short arms, from their allelic divergence of {a1 * 100:g}% and {a2 * 100:g}%)", HET)
    need(P, f"The other times are R times {T0:,.0f} generations, the coalescence time of two alleles at the cohort median allelic divergence of {pct(al)}", HET)
    need(P, f"Times assume {mant:.1f}×10^{ex} substitutions per base per generation", HET)

    # ---- duplicon copy trees (final33_reruns/dup_scipy/final)
    dj = json.loads(A.raw(DUP)); fams = dj["families"]; PR = dj["parameters"]; fact("no family failed", not any("error" in v for v in fams.values()), DUP)
    ex_ = dj["inputs"]["exclude"]; cf = dj["inputs"]["copies_fasta"]; rm = A.raw(D + "remove33.txt").split()
    fact("the duplicon run dropped the 33 removed ends and kept the final windows", ex_["n_names"] == ex_["dropped"]["copies"] == len(rm) and sum(cf["arms"].values()) == cf["n_windows"] - len(rm) == n_win, DUP)
    info = {}
    for f, v in fams.items():
        r = v["regimes"]["regime_f8192"]; lab = r["strata"]["all_blocks"]["arm"]["labels"]; s = v["sampling"]
        info[f] = dict(arms=len(lab), own=sum(x["mono_point"] == 1 for x in lab.values()), sampled=len({h for hs in s["haplotypes"].values() for h in hs}), carry=len(r["copies_per_haplotype"]), mode=s["mode"], v=v)
    drawn = {f: x for f, x in info.items() if x["arms"] >= 2}; perarm = {f: x for f, x in drawn.items() if x["mode"] == "per_arm"}
    par = sorted(f for f, x in drawn.items() if all(a.startswith(("chrX", "chrY")) for a in x["v"]["arms"])); onearm = sorted(set(fams) - set(drawn))
    fact("no end forms its own clade in any of the pseudoautosomal families", all(drawn[f]["own"] == 0 for f in par), DUP)
    fact("every end forms its own clade in FAM87, FRG2 and TUBB8", all(drawn[f]["own"] == drawn[f]["arms"] for f in ("FAM87", "FRG2", "TUBB8")), DUP)
    bt = {(f, a): round(100 * l["boot_monophyly_frac"]) for f in drawn for a, l in drawn[f]["v"]["regimes"]["regime_f8192"]["strata"]["all_blocks"]["arm"]["labels"].items() if l["mono_point"] == 1}
    frg = {v for (f, _), v in bt.items() if f == "FRG2"}; fact("both FRG2 clades return in the same share of bootstrap trees", len(frg) == 1, DUP); frg = frg.pop(); rest = min(v for (f, _), v in bt.items() if f != "FRG2")
    DM = "scripts/cladistics/duplicon_monophyly.py"; need(P, f"FRG2 ({frg}% of bootstrap trees) and TUBB8", DUP); need(L, f"(FRG2 in {frg}% of bootstrap trees)", DUP)
    need(P, f"In {A.grab(DM, r'^N_BOOT = (\d+)', int)} bootstrap trees (alignment blocks of {A.grab(DM, r'^BLOCK = (\d+)', int)} columns drawn with replacement), the clades of single arms return in at least {rest}% of the trees, except the two of FRG2 ({frg}%)", DUP + " + " + DM)
    fact("IL9R and WASIR2 form their own clades apart from their pseudoautosomal (X and Y) arms", all(drawn[f]["own"] == sum(not a.startswith(("chrX", "chrY")) for a in drawn[f]["v"]["arms"]) for f in ("IL9R", "WASIR2")), DUP)
    fact("no end forms its own clade in D4Z4, CIC, FAM138, OR4G, AGGF1, CLUH and WASHC1", all(drawn[f]["own"] == 0 for f in ("D4Z4_DUX4L", "CIC", "FAM138", "OR4G", "AGGF1", "CLUH", "WASHC1")), DUP)
    fact("only some ends form their own clade in WASH, DDX11L, SEPTIN14, OR4F and FAM157", all(0 < drawn[f]["own"] < drawn[f]["arms"] for f in ("WASH", "DDX11L", "SEPTIN14", "OR4F", "FAM157")), DUP)
    need(P, f"{W[len(onearm)]} families had copies on one arm only and were not drawn".replace(W[len(onearm)], W[len(onearm)].capitalize(), 1), DUP)
    need(P, f"in the acrocentric short arms and in all {W[len(par)]} pseudoautosomal families", DUP); need(L, f"in the acrocentric short arms and in all {W[len(par)]} pseudoautosomal families", DUP)
    need(P, f"The acrocentric short-arm repeat and the {W[len(par)]} pseudoautosomal families (controls) are drawn last", DUP)
    ac = json.loads(A.raw(ACRO))["families"]["ACRO_P_REPEAT"]; ar = ac["regimes"]["regime_f8192"]; alab = ar["strata"]["all_blocks"]["arm"]["labels"]
    a_samp, a_carry = len({h for hs in ac["sampling"]["haplotypes"].values() for h in hs}), len(ar["copies_per_haplotype"])
    mm = lambda xs: (min(xs), max(xs)); sa, ca, sp = mm([x["sampled"] for x in drawn.values()]), mm([x["carry"] for x in drawn.values()]), mm([x["sampled"] for x in perarm.values()])
    need(P, f"We built trees of the copies of {len(drawn)} gene families that have copies at two or more ends across the {n_asm} haplotypes, together with the acrocentric short-arm repeat "
         f"(copies from {sa[0]} to {sa[1]} sampled haplotypes per family and {a_samp} for the acrocentric short-arm repeat", DUP)
    need(L, f"We built neighbour-joining trees of the copies of {len(drawn)} gene families that have copies at two or more ends, together with the acrocentric short-arm repeat, from {sa[0]} to {sa[1]} sampled haplotypes per family "
         f"({ca[0]} to {ca[1]} of them carry copies) and {a_samp} for the repeat ({a_carry} carry copies)", DUP)
    need(P, f"the neighbour-joining tree of its copies in {sa[0]} to {sa[1]} sampled haplotypes, of which {ca[0]} to {ca[1]} carry copies ({a_carry} of {a_samp} sampled for the acrocentric short-arm repeat", DUP)
    own = lambda x: f"{x['own']} of {x['arms']}"; arow = {"own": sum(x["mono_point"] == 1 for x in alab.values()), "arms": len(alab)}
    need(P, f"copies from different ends interleave ({own(arow)}, {own(info['DDX11L'])} and {own(info['OR4G'])} ends form their own clade), whereas in TUBB8 the copies of each end form their own clade ({own(info['TUBB8'])})", DUP + " + " + ACRO)
    f4 = ["ACRO_P_REPEAT"] + re.findall(r'"(\w+)"', re.search(r'ACRO_P_REPEAT"\)\] \+ \[.*?for f in \(([^)]+)\)', A.raw(FIG4), re.S).group(1)); o4 = {f: arow if f == "ACRO_P_REPEAT" else info[f] for f in f4}
    mix, apart = [f for f in f4 if o4[f]["own"] < o4[f]["arms"]], [f for f in f4 if o4[f]["own"] == o4[f]["arms"]]; fact("of the families of panel d, TUBB8 is the only one whose ends all form their own clade", apart == ["TUBB8"], FIG4 + " + " + DUP + " + " + ACRO)
    need(P, f"Copy trees of {W[len(f4)]} duplicon families (neighbour-joining topology", FIG4 + " + " + DUP + " + " + ACRO); need(L, f"Fig. 4d now shows copy trees of {W[len(f4)]} duplicon families, where copies of different ends interleave in {W[len(mix)]} and stay apart in {apart[0]}", FIG4 + " + " + DUP + " + " + ACRO)
    A.exempt(L, "because exchange makes the two loci a single pool", E[4]); A.exempt(P, "R=1 is complete mixing, in which the two loci behave as a single pool", E[4]); A.exempt(P, "the recombination rates of the two copies of a fixed segmental duplication are modestly correlated", E[5])
    fact("the acrocentric short-arm repeat sampling avoids the 33 removed ends", not any(tuple(h.split("#")) + (a,) in
         {tuple(re.match(r"([^#]+)#([^#]+)#.*_(chr[0-9XY]+_[pq]arm)$", l).groups()) for l in A.raw(D + "remove33.txt").split()} for a, hs in ac["sampling"]["haplotypes"].items() for h in hs), ACRO)
    PF = D + "pgfam_families.tsv"; pf = A.tsv(PF); nfam = sum(int(r["arms_final_windows"]) >= 2 for r in pf); oldf = {r["family"] for r in A.tsv(D + "families.stem.tsv")}
    fact("the recount on all 18,827 windows reproduces the published list of families on two or more arms", {r["family"] for r in pf if int(r["arms_all_windows"]) >= 2} == oldf, PF + " + " + D + "families.stem.tsv")
    mlen = {r["family"]: int(r["median_length_final_windows"]) for r in pf}; named = {f for f in mlen if not re.match(r"(LOC|LINC|MIR)", f) and int(next(r for r in pf if r["family"] == f)["arms_final_windows"]) >= 2}
    longer = {f for f in named if mlen[f] >= 1000}; merged = {"D4Z4_DUX4L" if f in ("DUX4", "DUX4L") else f for f in longer} | {"OR4F", "OR4G"}; MINLEN = min(mlen[f] for f in longer) // 1000
    fact("the tested families are the named families (gene symbols, not LOC, LINC or MIR identifiers) on two or more arms whose median copy is longer than 1 kb, with DUX4 and DUX4L merged as the D4Z4 unit, plus OR4F and OR4G", merged == set(fams), PF)
    need(P, f"Of {nfam} families with copies on at least two arms in at least {A.grab('scripts/ci/audit_groups/make_homogenization_sources.py', r'>= (0.10) \* len', float) * 100:.0f}% of the haplotypes, we tested {len(fams)}: "
         f"the named families with a median copy longer than {MINLEN} kb, plus OR4F and OR4G", PF)
    need(P, f"reference of up to {PR['REF_MAX'] / 1000:g} kb from its CHM13 copy", DUP); need(P, f"kept copies aligned at \\geq {PR['MIN_UNIT_ID'] * 100:.0f}% identity (at most {W[PR['MAX_COPIES_PER_WINDOW']]} evenly spaced copies per window) in {PR['MAX_HAPS']} haplotypes", DUP)
    need(P, f"or, for the {len(perarm)} drawn families and the acrocentric short-arm repeat in which fewer than {PR['MIN_COMMON_HAPS']} haplotypes have a window on every arm, in up to {PR['MAX_HAPS_PER_ARM']} haplotypes per arm "
         f"({sp[0]} to {sp[1]} haplotypes per family, {a_samp} for the acrocentric short-arm repeat)", DUP)
    fc = {f: x["v"]["flank_control"]["regimes"]["f8192"] for f, x in info.items()}; combos = [(f, a, e) for f, r in fc.items() for a, e in r["arms"].items() if "error" not in e]
    one = all(all(l["n_copies"] == 1 and l["mono_point"] == 1 for l in e["labels"].values()) for _, _, e in combos); fact("every flank control tree has one copy per haplotype, each its own clade", one, DUP)
    xa = {f: {a: n for a, n in r["cross_arm_alignments"].items() if n} for f, r in fc.items() if any(r["cross_arm_alignments"].values())}; fact("flank copies on another arm occur only between the X and Y short arms", all(set(a) <= {"chrX_parm", "chrY_parm"} for a in xa.values()), DUP)
    nh = sorted({len(e["labels"]) for _, _, e in combos}); fk = A.grab("scripts/cladistics/duplicon_monophyly.py", r"flanking_(\d+)kb\.fa\.gz")
    need(P, f"on the adjacent {fk} kb of unique sequence finds one copy per haplotype in each of the {len(combos)} family and arm combinations we could test ({len({a for _, a, _ in combos})} arms, {nh[0]} or {nh[1]} haplotypes each), "
         f"and no copy on another arm except between the X and Y short arms of {W[len(xa)]} pseudoautosomal families", DUP)
    need(L, f"on the adjacent {fk} kb of unique sequence finds one copy per haplotype in each of the {len(combos)} family and arm combinations we could test ({len({a for _, a, _ in combos})} arms), "
         f"and no copy on another arm except between the X and Y short arms of {W[len(xa)]} pseudoautosomal families", DUP)

    # ---- gene conversion: GENECONV parameters (scripts that ran the final analysis)
    GC = "scripts/conversion/geneconv_families.py"; batch = A.grab("scripts/final33_reruns/gcall_lambda.sh", r"--batch-haps (\d+) --jobs 32 > \$W/gc_tubb8", int)
    mc, mcd = A.grab(GC, r'"--min-complete", type=float, default=([\d.]+)', float), A.grab(GC, r'"--max-cons-dist", type=float,\s+default=([\d.]+)', float)
    mf = A.grab("scripts/conversion/geneconv_summary.py", r'"--min-frags", type=int, default=(\d+)', int); sp_ = A.grab("scripts/conversion/geneconv_summary.py", r'float\(f\["sim_p"\]\) < ([\d.]+) / nb', float)
    gv = A.grab("scripts/conversion/geneconv_families.py", r"patched (\d+\.\d+a)")
    A.exempt(P, f"GENECONV {gv}", E[1])
    need(P, f"across all haplotypes in batches of {batch} haplotypes, after removing copies with less than {mc * 100:.0f}% of columns or more than {mcd * 100:.0f}% divergence from the consensus of their own arm", GC)
    need(P, f"when it appeared in at least {W[mf]} fragments between arms with simulated p < {sp_:g} divided by the number of batches", "scripts/conversion/geneconv_summary.py")
    # GENECONV events from the cross-arm fragments of the final runs (scripts/conversion/geneconv_summary.py rule: a copy recurs when it is in at least mf fragments with simulated p < sp_ / number of batches of its family)
    GN = ("tubb8", "rest", "acro"); gb = [r for g in GN for r in A.tsv(D + f"gc_{g}.summary.tsv")]; gf = [r for g in GN for r in A.tsv(D + f"gc_{g}.fragments.cross_arm.tsv")]
    gfam = lambda a: re.sub(r"_b\d+$", "", a); nbat, ncross, nsig, frg = defaultdict(int), defaultdict(int), defaultdict(int), defaultdict(lambda: defaultdict(list))
    for r in gb: nbat[gfam(r["alignment"])] += 1
    for r in gf:
        g_ = gfam(r["alignment"]); ncross[g_] += 1
        if float(r["sim_p"]) < sp_ / nbat[g_]:
            nsig[g_] += 1; nm = r["names"].split(";")
            for x in nm: frg[g_][(r["alignment"], x)].append((r["begin"], r["end"], tuple(sorted(y for y in nm if y != x))))
    recur = {g_: {k_: v for k_, v in d.items() if len(v) >= mf} for g_, d in frg.items()}
    gs = [l.split("\t") for l in A.raw(D + "geneconv.summary.txt").splitlines() if l.count("\t") >= 7][1:]
    fact("our recount of batches, cross-arm fragments, significant fragments and recurrent copies reproduces every family row of the GENECONV summary of the run", {g_[0] for g_ in gs} == set(nbat) and
         all((int(g_[1]), int(g_[4]), int(g_[5]), int(g_[6])) == (nbat[g_[0]], ncross[g_[0]], nsig[g_[0]], len(recur.get(g_[0], {}))) for g_ in gs), D + "geneconv.summary.txt + " + D + "gc_*")
    def gc_events(fam, lvl):  # recurrent copies that carry the same fragments (same columns, same partner copies) in the same batch are one converted segment
        g_ = [k_ for k_ in nbat if re.fullmatch(rf"{fam}(_\w+)?_f\d+_{lvl}", k_)]; assert len(g_) == 1, (fam, lvl, g_)
        return {(b, frozenset(fr)) for (b, _), fr in recur.get(g_[0], {}).items()}, sum(1 for _ in recur.get(g_[0], {}))
    evs = {f: gc_events(f, "arrays") for f in ("TUBB8", "SEPTIN14", "OR4F")}; nE = {f: len(v[0]) for f, v in evs.items()}
    fact("the units give the same events as the arrays in TUBB8, SEPTIN14 and OR4F", all(len(gc_events(f, "units")[0]) == nE[f] for f in nE), D + "gc_*")
    fact(f"TUBB8 has {evs['TUBB8'][1]} recurrent copies in {nE['TUBB8']} events and SEPTIN14 has {evs['SEPTIN14'][1]} recurrent copies in {nE['SEPTIN14']} event (the copies of two individuals with the same fragments and partner copies), the event rule of the Methods", evs["TUBB8"][1] == nE["TUBB8"] and evs["SEPTIN14"][1] > nE["SEPTIN14"], D + "gc_*")
    sep = [fr for b, fr in evs["SEPTIN14"][0]][0]; partners = {x.split("_")[0] for _, _, ps in sep for x in ps}
    SPN = D + "geneconv_event_spans.tsv"; spn = [r for r in A.tsv(SPN) if r["family_level"].startswith("SEPTIN14") and r["family_level"].endswith("_units")]
    fact("the SEPTIN14 event spans of the two 2q copies hold the GENECONV partner arms, and no span lies inside one Alu", {r["partner_arm"] for r in spn} == partners and all(r["inside_one_alu"] == "0" for r in spn), SPN)
    fact("every SEPTIN14 span contains AluSz or AluSq2 sequence and the two 2q copies have the same span lengths", all(int(r["alu_bp_in_span"]) > 0 and re.search(r"AluS[zq]", r["repeatmasker_overlaps(name:class:bp_in_span)"]) for r in spn) and sorted(int(r["length_bp"]) for r in spn if "HG02145" in r["copy"]) == sorted(int(r["length_bp"]) for r in spn if "HG02055" in r["copy"]), SPN)
    lens = [int(r["length_bp"]) for r in spn]; u = max(int(r["contig_end"]) for r in spn if "HG02145" in r["copy"]) - min(int(r["contig_start"]) for r in spn if "HG02145" in r["copy"]) + 1
    pa = sorted(partners, key=lambda a: (int(a[:-1]), a[-1])); pl = ", ".join(pa[:-1]) + " and " + pa[-1]
    for d in (P, L): need(d, f"The SEPTIN14 event comprises fragments of {min(lens)} to {max(lens):,} bp, within {u / 1000:.1f} kb, that {W[len({r['copy'] for r in spn})]} copies on 2q share with copies on {pl}, and each fragment contains an AluSz or AluSq2 element", SPN + " + " + D + "septin14_repeatmasker_rows.tsv")

    nof = lambda n: "none" if n == 0 else W[n]; fact("GENECONV ran on the five families that the text names", {g_.split("_f8192")[0] for g_ in nbat} == {"TUBB8_TUBB8B", "OR4F", "SEPTIN14", "D4Z4_DUX4L", "ACRO_P_REPEAT"}, D + "gc_*.summary.tsv")
    need(P, f"detects {W[nE['TUBB8']]} events among TUBB8 copies, {W[nE['SEPTIN14']]} in SEPTIN14", D + "gc_*.fragments.cross_arm.tsv + gc_*.summary.tsv + scripts/conversion/geneconv_summary.py"); need(P, f"and {nof(nE['OR4F'])} in OR4F", D + "gc_*")
    # copies that GENECONV flags in D4Z4 and in the acrocentric short-arm repeat: read support and arms of the fragment
    rcp = {g_[0]: [c.split(":")[0] for c in g_[7].split(",") if c] for g_ in gs}; d4, ac = rcp["D4Z4_DUX4L_f8192_units"], rcp["ACRO_P_REPEAT_f8192_units"]
    RS = A.tsv(D + "geneconv_copy_read_support.tsv"); rs_ = lambda fam, role, tech: [r for r in RS if r["family"] == fam and (r["role"] == "flagged") == (role == "flagged") and r["technology"] == tech]
    fact("the read-support table holds the copies GENECONV flags in D4Z4 and in the acrocentric repeat", sorted(r["copy"] for r in rs_("D4Z4", "flagged", "ont")) == sorted(d4) and sorted(r["copy"] for r in rs_("ACRO_P_REPEAT", "flagged", "ont")) == sorted(ac), D + "geneconv_copy_read_support.tsv + " + D + "geneconv.summary.txt")
    fact("the flagged D4Z4 copies are on one arm", {c.split("_")[0] for c in d4} == {"4q"}, D + "geneconv.summary.txt")
    fact("no HiFi read spans a flagged D4Z4 copy", all(r["spanning_reads"] == "0" for r in rs_("D4Z4", "flagged", "hifi")), D + "geneconv_copy_read_support.tsv")
    pct = lambda rr: [100 * int(r["discordant_columns"]) / int(r["columns"]) for r in rr]; of, oc = pct(rs_("D4Z4", "flagged", "ont")), pct(rs_("D4Z4", "control", "ont"))
    need(P, f"In D4Z4, GENECONV flags {W[len(d4)]} copies on 4q. No HiFi read spans any of them, and the ONT reads disagree with the assembly at {min(of):.1f} to {max(of):.1f}% of their positions (median {st.median(oc):.1f}% in {W[len(oc)]} neighbouring copies)", D + "geneconv_copy_read_support.tsv + " + D + "geneconv.summary.txt")
    FA_ = A.tsv(D + "geneconv_flagged_copy_arms.tsv"); own = {r["copy"]: int(r["identical_other_haplotypes"]) for r in FA_ if r["part"] == "fragment" and r["arm"] == r["own_arm"]}
    fact("every flagged acrocentric copy has copies identical over its fragment on its own arm, in other haplotypes, and HiFi reads span it without a discordant column", sorted(own) == sorted(ac) and all(v > 0 for v in own.values()) and all(int(r["spanning_reads_mapq20"]) > 0 and r["discordant_columns"] == "0" for r in rs_("ACRO_P_REPEAT", "flagged", "hifi")), D + "geneconv_flagged_copy_arms.tsv + " + D + "geneconv_copy_read_support.tsv")
    need(P, f"GENECONV also flags {W[len(ac)]} copies of the acrocentric short-arm repeat, but copies identical over the flagged fragment also lie on the copy's own arm", D + "geneconv_flagged_copy_arms.tsv + " + D + "geneconv.summary.txt")
    need(L, f"GENECONV detects {W[nE['TUBB8']]} events among TUBB8 copies, {W[nE['SEPTIN14']]} in SEPTIN14", D + "gc_*.fragments.cross_arm.tsv + gc_*.summary.tsv + scripts/conversion/geneconv_summary.py"); need(L, f"and {nof(nE['OR4F'])} in OR4F, and we discard its calls in the other {W[5 - 3]}", D + "gc_*")
    k = A.grab("scripts/conversion/junction_kmers.py", r'add_argument\("--k", type=int, default=(\d+)\)', int); need(P, f"canonical {k}-mers specific to the converted segment", "scripts/conversion/junction_kmers.py")
    A.exempt(P, "1000 Genomes", E[1]); A.exempt(L, "1000 Genomes", E[1])
    # genome-wide scans of 2 kb bins and of single sites
    CS_, SS = "scripts/conversion/conversion_scan.py", "scripts/conversion/conversion_sites.py"; binw = A.grab(CS_, r'"--bin", type=int, default=(\d+)', int) / 1000; cov = A.grab(CS_, r'"--min-cov", type=float, default=([\d.]+)', float)
    mal, mac = A.grab(CS_, r'"--min-alleles", type=int, default=(\d+)', int), A.grab(CS_, r'"--min-arm-copies", type=int, default=(\d+)', int); dl = A.grab(CS_, r'"--min-delta", type=float, default=([\d.]+)', float)
    need(P, f"alignments were cut into {binw:g} kb bins, and for every other haplotype we kept the record covering most of the bin (at least {cov * 100:.0f}%)", CS_)
    need(P, f"A bin is converted when it has at least {mal} allelic copies and the median divergence to the copies of some other arm, with at least {mac} copies, is lower than the median allelic divergence by at least {dl * 100:g}%", CS_)
    cs_ = A.raw(CS_); fact("the scan takes the upper of the two middle values and keeps the first of two records that cover a bin equally", "v = sorted(v)\n    return v[len(v) // 2]" in cs_ and "if a > best[b].get(q, (0, 0))[0]:" in cs_, CS_)
    need(P, f"For an even number of copies we take the upper of the two middle values, and when two alignments of a haplotype cover a bin equally we keep the first in the file", CS_)
    mcop, hi_, lo_, msit = A.grab(SS, r'"--min-copies", type=int, default=(\d+)', int), A.grab(SS, r'"--hi", type=float, default=([\d.]+)', float), A.grab(SS, r'"--lo", type=float, default=([\d.]+)', float), A.grab(SS, r'"--min-sites", type=int, default=(\d+)', int)
    need(L, f"The {binw:g} kb scan cannot see conversion tracts shorter than a bin", CS_); need(L, f"using at least {mcop} copies of each", SS)
    need(L, f"where at least {hi_ * 100:.0f}% of the copies of another arm share the haplotype's base and at most {lo_ * 100:.0f}% of the copies of its own arm do, and a tract where at least {W[msit]} donor-type sites run", SS)
    # 2 kb scan results (all.log, all.tracts.tsv, partition_conv.tsv, all.flagger.tsv)
    lg = D + "all.log"; ntr, nloc = A.grab(lg, r"(\d+) windows, \d+ tracts, \d+ embedded", int), A.grab(lg, r"(\d+) loci, \d+ in one individual", int); nemb = A.grab(lg, r"windows, \d+ tracts, (\d+) embedded", int)
    fact("the scan covers the final windows", ntr == n_win, lg)
    tr = A.tsv(D + "all.tracts.tsv.xz"); fact("all.tracts.tsv holds the embedded tracts", len(tr) == nemb, D + "all.tracts.tsv.xz"); shared = sum(int(r["n_other_individuals"]) > 0 for r in tr)
    need(P, f"a scan of the alignments in {binw:g} kb bins finds {nemb:,} tracts, at {nloc:,} distinct positions, in which a haplotype is closer to another end than to its own arm, and {shared / len(tr) * 100:.0f}% of the tracts are shared between individuals", lg + " + " + D + "all.tracts.tsv.xz")
    need(L, f"A scan of all windows in {binw:g} kb bins finds {nemb:,} tracts at {nloc:,} distinct positions in which a haplotype is closer to another end than to its own arm, and {shared / len(tr) * 100:.0f}% of the tracts are shared between individuals", lg + " + " + D + "all.tracts.tsv.xz")
    # pairs of recipient and donor arm outside the acrocentric short arms and the pseudoautosomal regions, tracts merged by overlapping distance from the telomere
    pos = {}
    for r in tr: pos.setdefault((r["arm"], r["paralog_arm"]), []).append((r["community"], int(r["d0"]), int(r["d1"])))
    npos = {}
    for k_, g_ in pos.items():
        end_ = -1; npos[k_] = 0
        for _, s_, e_ in sorted(g_, key=lambda x: x[1:]): npos[k_] += s_ > end_; end_ = max(end_, e_)
    fact("the positions counted here are the positions of the scan", sum(npos.values()) == nloc, D + "all.tracts.tsv.xz")
    parc = {r["community"] for r in tr if r["arm"].startswith(("chrX", "chrY"))}
    out_ = {k_: n_ for k_, n_ in npos.items() if pos[k_][0][0] not in parc | {acro_c}}; don_ = {}
    for a_, b_ in out_: don_.setdefault(a_, set()).add(b_)
    need(P, f"Outside the acrocentric short arms and the pseudoautosomal regions, {sum(n_ > 1 for n_ in out_.values())} of the {len(out_)} pairs of recipient and donor arm carry tracts at two or more positions (median {st.median(out_.values()):g}), and {sum(len(x) > 1 for x in don_.values())} of {len(don_)} recipient arms have two or more donor arms", D + "all.tracts.tsv.xz")
    pc = [l.rstrip("\n").split("\t") for l in A.raw(D + "partition_conv.tsv").splitlines()]; pc = [x for x in pc if x[0].endswith("freq754.tsv")]; fact("partition_conv.tsv has one line for the 754-seed partition", len(pc) == 1, D + "partition_conv.tsv")
    fr = {m.group(1): float(m.group(2)) for x in pc[0][1:] for m in [re.match(r"(\w+) ([\d.]+) \(", x)]}
    OFS = D + "one_founder_share.tsv"; os_ = defaultdict(lambda: [0, 0.0, 0.0])  # community: bins with a paralogous arm, converted bins, converted bins that one copy per arm gives at most
    for r in (x for x in A.tsv(OFS) if x["community"] != "none"): v_ = os_[r["community"]]; v_[0] += int(r["bins"]); v_[1] += float(r["converted"]); v_[2] += int(r["bins"]) * float(r["predicted_percent_source_of_every_copy"]) / 100
    ob = {c: 100 * v[1] / v[0] for c, v in os_.items()}; ep = {c: 100 * v[2] / v[0] for c, v in os_.items()}; cs = sorted(ob, key=lambda c: int(c[1:])); up = [c for c in cs if ob[c] > ep[c]]; dn = [c for c in cs if c not in up]
    ex_ = {c: 100 * (ob[c] / ep[c] - 1) for c in up}; big_, sm_ = [c for c in up if ex_[c] >= 10], [c for c in up if ex_[c] < 10]; hi_ = max(up, key=lambda c: ob[c]); smv = {f"{ex_[c]:.0f}" for c in sm_}; fact("every community has a converted share and the share of one copy per arm, and the two small excesses round to the same percentage", len(cs) == 15 and len(sm_) == 2 and len(smv) == 1, OFS)
    need(L, f"By community, each against its own maximum from the same simulations, the converted share is {min(ex_[c] for c in big_):.0f} to {max(ex_[c] for c in big_):.0f}% higher in {', '.join(big_[:-1])} and {big_[-1]} ({ob[hi_]:.1f}% against {ep[hi_]:.1f}% in {hi_}), {smv.pop()}% higher in {sm_[0]} and {sm_[1]}, and lower in the other {W[len(dn)]} ({ob['C2']:.2f}% against {ep['C2']:.2f}% in C2, {ob[acro_c]:.1f}% against {ep[acro_c]:.1f}% in the acrocentric short arms)", OFS)
    fa = next(r for r in A.tsv(D + "all.flagger.tsv") if r["community"] == "ALL"); n1, n2 = int(fa["singleton_tracts"]), int(fa["shared_tracts"]); fl = (n1 * float(fa["singleton_flagged_frac"]) + n2 * float(fa["shared_flagged_frac"])) / (n1 + n2)
    # HiFi read support of sampled tracts and events (paper_prep/_brainstorming/final33_hifi, seed 20261124 on the final tracts)
    HS = "paper_prep/_brainstorming/final33_hifi/"; sc = A.raw(HS + "score.txt"); gs = re.findall(r"== (bins|sites)/(singleton|shared): (\d+) of (\d+) with 0 discordant", sc)
    nb = {(m, s): (int(k), int(n)) for m, s, k, n in gs}; kb_, nb_ = sum(v[0] for (m, s), v in nb.items() if m == "bins"), sum(v[1] for (m, s), v in nb.items() if m == "bins"); fact("all sampled tracts have no discordant read column", kb_ == nb_, HS + "score.txt")
    MINR = A.grab("scripts/conversion/read_support_region.py", r"if len\(bases\) >= (\d+) and", int); MQ = A.grab("scripts/conversion/read_support_region.py", r'"--min-mapq", type=int, default=(\d+)', int)
    sdep = {(m.group(1), m.group(2), int(m.group(3))): (int(m.group(4)), int(m.group(5))) for m in re.finditer(r"(bins|sites)/(singleton|shared) (\d+)\.tsv disc=(\d+) depth=(\d+)", sc)}
    bcov = sum(d >= MINR and x == 0 for (m, s_, i), (x, d) in sdep.items() if m == "bins")
    tidx = {}
    for r in tr:
        m_ = re.match(r"^(.+):(\d+)-\d+_chr\w+$", r["target"]); tidx[(m_.group(1), r["arm"], int(r["start"]) + int(m_.group(2)) - 1, int(r["end"]) + int(m_.group(2)) - 1)] = int(r["n_other_individuals"])
    bs = {k_: [tidx.get((x[5], x[3], int(x[6]), int(x[7]))) for x in (l.split("\t") for l in A.raw(HS + f"sample.bins_{k_}.tsv").splitlines())] for k_ in ("singleton", "shared")}
    fact("the sampled tracts are tracts of the final scan, the one-individual ones without and the shared ones with another individual", all(v is not None for x in bs.values() for v in x) and all(v == 0 for v in bs["singleton"]) and all(v > 0 for v in bs["shared"]), HS + "sample.bins_*.tsv")
    need(P, f"In {bcov} of the {nb_} tracts we sampled, at least {W[MINR]} HiFi reads with mapping quality of at least {MQ} cover the tract and at no position do they disagree with the assembly, and {100 - fl * 100:.1f}% of tracts avoid regions flagged by assembly quality control", HS + "score.txt + " + D + "all.flagger.tsv")
    need(P, f"({fl * 100:.2f}% of tracts and {float(fa['bins_flagged_frac']) * 100:.2f}% of scored bins overlap a call)", D + "all.flagger.tsv")
    mf = A.grab("scripts/conversion/read_support_region.py", r'"--min-frac", type=float, default=([\d.]+)', float); need(P, f"disagrees when more than {mf * 100:.0f}% of at least {W[MINR]} read bases differ from the assembly", "scripts/conversion/read_support_region.py")
    need(P, f"inspected HiFi reads at {nb[('bins', 'singleton')][1]} tracts found in one individual and {nb[('bins', 'shared')][1]} shared tracts", HS + "score.txt")
    # site-level scan (null.log, sites.sig.flagger_events.tsv, sites.sig.flagger.tsv)
    nl = D + "null.log"; runs, sig = A.grab(nl, r"runs (\d+), significant \(E_ge", int), A.grab(nl, r"significant \(E_ge <= [\d.]+ in their pair\) (\d+);", int)
    exp_, fdr, eth = A.grab(nl, r"expected false significant runs <= ([\d.]+)", float), A.grab(nl, r"\(FDR <= ([\d.]+)\)", float), A.grab(nl, r"significant \(E_ge <= ([\d.]+) in their pair\)", float)
    nev = A.grab(nl, r"events all: \d+, with a significant run (\d+)", int)
    need(L, f"we kept a run only when fewer than {eth:g} runs at least as long are expected by chance in that window", nl)
    need(L, f"Of {runs:,} runs, {sig:,} pass, with at most {exp_:.0f} expected by chance (false discovery rate at most {fdr * 100:.1f}%)", nl)
    ev = A.tsv(D + "sites.sig.flagger_events.tsv.xz"); fact("the event table holds the events with a passing run", len(ev) == nev, D + "sites.sig.flagger_events.tsv.xz")
    need(L, f"{nev:,} events contain a passing run", nl)
    fe = D + "sites.sig.flagger_events.log"; nfl, nnb, ncl = (A.grab(fe, rf"'{k}': (\d+)", int) for k in ("flagged", "no_bed", "clean"))
    ft = next(r for r in A.tsv(D + "sites.sig.flagger.tsv") if r["community"] == "ALL"); m1, m2 = int(ft["singleton_tracts"]), int(ft["shared_tracts"])
    fl2 = (m1 * float(ft["singleton_flagged_frac"]) + m2 * float(ft["shared_flagged_frac"])) / (m1 + m2); bf = float(ft["bins_flagged_frac"])
    fact("the clean, flagged and no-bed events add up to the events with a passing run", ncl + nfl + nnb == nev, fe)
    need(L, f"{fl2 * 100:.1f}% of these events overlapped an HMM-Flagger call of the HPRC release against {bf * 100:.2f}% of scored {binw:g} kb bins, so we removed the {nfl} events that overlap a call and the {nnb} events of samples without Flagger calls",
         D + "sites.sig.flagger.tsv + " + fe)
    cl_ = [r for r in ev if r["flagger"] == "clean"]; one_ = sum(r["n_individuals_locus"] == "1" for r in cl_); na = sum(r["n_individuals_locus"] in ("NA", "") for r in cl_)
    shr = len(cl_) - one_ - na; outs = sum(r["bin_tract_overlap"] == "0" for r in cl_)
    fact("the clean events of the table are the clean events of the Flagger log", len(cl_) == ncl, fe)
    need(L, f"After these filters {len(cl_):,} events remain, with median length {st.median(int(r['span']) for r in cl_):g} bp and {st.median(int(r['n_sites']) for r in cl_):g} donor-type sites", D + "sites.sig.flagger_events.tsv.xz")
    need(L, f"We find {one_:,} of them in a single individual, {shr:,} shared between individuals and {na} without an individual count at their locus, and {outs:,} lie outside the {binw:g} kb tracts", D + "sites.sig.flagger_events.tsv.xz")
    # the two TUBB8 cases
    t38 = [r for r in ev if r["sample"] == "HG01884" and r["hap"] == "2" and r["arm"] == "chr18_parm" and r["cls"] == "terminal" and r["primary_donor"] == "chr10_parm"]; fact("one terminal 10p-type event in the maternal 18p window of HG01884", len(t38) == 1, D + "sites.sig.flagger_events.tsv.xz")
    # the maternal 10p of HG03239: sites where the paternal 10p differs from the maternal 10p (minimap2 of the four windows), and the run of consecutive sites at which the maternal 10p carries the paternal 18p base
    HST = D + "hg03239_10p_sites.tsv"; hs = A.tsv(HST); runs, cur = [], []
    for r in hs:
        if r["mat10p"] == r["pat18p"]: cur.append(r)
        elif cur: runs.append(cur); cur = []
    if cur: runs.append(cur)
    tract = max(runs, key=len); s0, s1 = int(tract[0]["contig_pos"]), int(tract[-1]["contig_pos"])
    fact("every site of the table is a difference between the maternal and the paternal 10p, and the tract is the only run of two or more such sites at which the maternal 10p carries the paternal 18p base", all(r["mat10p"] != r["pat10p"] for r in hs) and sum(len(r) >= 2 for r in runs) == 1, HST)
    e10 = [r for r in ev if r["sample"] == "HG03239" and r["hap"] == "2" and r["arm"] == "chr10_parm"]; ne = int(e10[0]["n_sites"])
    fact(f"the one Flagger event on the maternal 10p window of HG03239 holds the first {ne} of the {len(tract)} sites of the tract (donor {e10[0]['primary_donor']}), the other {len(tract) - ne} come after its end",
         len(e10) == 1 and [int(x["window_offset"]) for x in tract if int(e10[0]["start"]) <= int(x["window_offset"]) < int(e10[0]["end"])] == [int(x["window_offset"]) for x in tract[:ne]] and ne < len(tract), HST + " + " + D + "sites.sig.flagger_events.tsv.xz")
    DG = D + "tubb8_hg01884_18p_diagnostic_sites.tsv"; dg = A.tsv(DG)
    f18 = min(int(r["contig_pos"]) for r in dg if r["call"] == "18p-type"); l10 = max(int(r["contig_pos"]) for r in dg if r["call"] == "10p-type" and int(r["contig_pos"]) < f18)
    fact("every diagnostic site up to the last 10p-type site is 10p-type and all but one site from the first 18p-type site on are 18p-type", all(r["call"] == "10p-type" for r in dg if int(r["contig_pos"]) <= l10) and sum(r["call"] != "18p-type" for r in dg if int(r["contig_pos"]) >= f18) == 1 and l10 < f18, DG)
    tel = [int(l.split("\t")[2]) + 1 for l in A.raw(D + "tubb8_hg01884_18p_start_repeatmasker.tsv").splitlines() if l.split("\t")[3] == "(CCCTAA)n"]; assert len(tel) == 1; tel = tel[0]  # first base after the telomere repeat (RepeatMasker, no header)
    JA = D + "tubb8_hg01884_junction_annotation.tsv"; ja = A.tsv(JA); mane = [r for r in ja if r["feature"] == "CDS" and "NM_001358689" in r["parent"]] or [r for r in ja if r["feature"] == "exon" and "NM_001358689" in r["parent"]]
    last = min(mane, key=lambda r: int(r["start"])); fact("the junction interval lies in the last (telomere-side) coding exon of the MANE TUBB8B transcript on the minus strand", int(last["start"]) <= l10 and f18 <= int(last["end"]) and last["strand"] == "-", JA)
    GS = D + "gc_tubb8.summary.tsv"; ak = {x.split(":")[0] for r in A.tsv(GS) if r["alignment"].startswith("TUBB8") for x in r["arms_kept"].split(";")}
    fact("the TUBB8 copy alignments hold only 10p and 18p copies", ak == {"10p", "18p"}, GS)
    AS = "scripts/conversion/proof_tubb8_align.sbatch"; mmv = A.grab(AS, r"against ALL [\d,]+ final flanks with minimap2 ([\d.]+)", str); nfl_ = sum(1 for _ in A.tsv("data/all-vs-all.1Mb.p95.id95.len.final33.tsv"))
    fact("the alignment job reads the keep list of the final flanks and checks its length", f'-eq {nfl_}' in (A.ROOT / AS).read_text(), AS)
    need(P, f"The TUBB8 alignment holds only 10p and 18p copies, so GENECONV can pair a 10p copy only with 18p copies, and we looked for the arms that carry a converted block by aligning it with minimap2 {A.lit(mmv, A.EXEMPT[1])} to all {nfl_:,} flanks", GS + " + " + AS)
    TS = D + "tubb8_hg03239_tract_sites.tsv"; ts = A.tsv(TS); TA = D + "tubb8_hg03239_tract_arm_summary.tsv"; ta = {r["arm"]: r for r in A.tsv(TA)}
    blk = sorted({int(r["contig_pos"]) for r in ts})[:8]; o10 = [r for r in ts if r["arm"] == "10p" and int(r["contig_pos"]) in blk]
    fact("the 9th site is common among 10p flanks, so the block is the first eight sites", any(r["arm"] == "10p" and int(r["contig_pos"]) == sorted({int(x["contig_pos"]) for x in ts})[8] and float(r["fraction"]) > 0.5 for r in ts), TS)
    TX = D + "tubb8_hg03239_tract_annotation.tsv"; ex1 = [r for r in A.tsv(TX) if r["feature"] == "exon" and "NM_177987" in r["parent"]]; ex1 = max(ex1, key=lambda r: int(r["end"]))
    fact("the eight-site block lies in the first exon of the MANE TUBB8 transcript (minus strand, highest coordinates)", int(ex1["start"]) <= blk[0] and blk[-1] <= int(ex1["end"]) and ex1["strand"] == "-", TX)
    c = lambda a: (int(ta[a]["carry_sites_1_to_8"]), int(ta[a]["flanks_with_copy_over_all_9_sites"]))
    fact("no other 10p flank carries the eight-site block and every 10p flank covers it", c("10p")[0] == 0 and c("10p")[1] == int(ta["10p"]["flanks_scanned"]), TA)
    blk_txt = f"a {blk[-1] - blk[0] + 1} bp block of {W[len(blk)]} variants that none of the other {c('10p')[1]} 10p flanks carries, whereas {c('16q')[0]} of the {c('16q')[1]} 16q flanks, {c('4q')[0]} of the {c('4q')[1]} 4q flanks and {c('18p')[0]} of the {c('18p')[1]} 18p flanks that cover the block carry it, so we cannot name the donor arm"
    RH, RJ = D + "read_sites_hg03239_tract.tsv", D + "read_sites_hg01884_junction.tsv"
    rh = [r for r in A.tsv(RH) if r["platform"] in ("hifi", "ont")]; rj = [r for r in A.tsv(RJ) if r["platform"] in ("hifi", "ont")]
    hh = [r for r in rh if r["platform"] == "hifi"]; hj = [r for r in rj if r["platform"] == "hifi"]
    fact("every HiFi read across the HG03239 block carries all nine tract alleles and every HiFi read across the HG01884 junction is 10p-type on the telomere side and 18p-type on the other", all(r["n_tract_allele"] == "9" for r in hh) and all(r["left_18p"] == "0" and r["right_10p"] == "0" and int(r["left_10p"]) > 0 and int(r["right_18p"]) > 0 for r in hj) and len(hh) == len(hj), RH + " + " + RJ)
    oh = [r for r in rh if r["platform"] == "ont"]; oj = [r for r in rj if r["platform"] == "ont"]
    fact("most ONT reads show the same pattern", sum(r["n_tract_allele"] == "9" for r in oh) > len(oh) / 2 and sum(int(r["left_10p"]) for r in oj) > 10 * sum(int(r["left_18p"]) for r in oj) and sum(int(r["right_18p"]) for r in oj) > 10 * sum(int(r["right_10p"]) for r in oj), RH + " + " + RJ)
    KS, KC = D + "kmers_count_hg01884_specific.tsv", D + "kmers_cooccur_hg03239_tract.tsv"; ks = {r["reads"].split("/")[1].split(".")[0]: r for r in A.tsv(KS)}; kc = {r["reads"].split("/")[1].split(".")[0]: r for r in A.tsv(KC)}
    TRIO = {"HG01884": ("HG01956", "HG01885"), "HG03239": ("HG03238", "HG03237")}  # child: (mother, father), 1000 Genomes pedigree file
    fact("the child and the mother carry the segment-specific sequence and the father does not, in both trios", all(int(ks[x]["kmers_seen"]) > 0 for x in ("HG01884", "HG01956")) and int(ks["HG01885"]["kmers_seen"]) == 0 and all(int(kc[x]["fragments_with_a_and_b"]) > 0 for x in ("HG03239", "HG03238")) and int(kc["HG03237"]["fragments_with_a_and_b"]) == 0, KS + " + " + KC)
    for d in (P, L):
        need(d, f"In HG01884 the maternal 18p carries 10p-type sequence from its telomere to contig position {l10:,} ({(l10 - tel + 1) / 1000:.0f} kb) and 18p-type sequence from position {f18:,}, so the junction lies in the last coding exon of TUBB8B", DG + " + " + JA)
        need(d, f"In HG03239 the maternal 10p carries, in the first exon of TUBB8, {blk_txt}", TS + " + " + TA + " + " + TX)
    q20 = [sum(int(r["mapq"]) >= 20 for r in v) for v in (hj, hh)]; fact("all HiFi reads across the HG01884 junction have mapping quality of at least 20", q20[0] == len(hj), RJ); mq = f"(with mapping quality of at least {A.lit('20', E[4])} for all {q20[0]} in HG01884 and for {W[q20[1]]} in HG03239)"
    oj = [r for r in rj if r["platform"] == "ont"]; nj = sum(int(r["left_10p"]) > int(r["left_18p"]) and int(r["right_18p"]) > int(r["right_10p"]) for r in oj); nh = sum(2 * sum(a == b for a, b in zip(r["alleles_at_9_sites"][:len(blk)], hh[0]["alleles_at_9_sites"])) > len(blk) for r in oh); ot = f"as do, at the majority of its sites, {nj} of {len(oj)} ONT reads in HG01884 and {nh} of {len(oh)} in HG03239"
    need(P, f"In each individual all {len(hh)} HiFi reads across the segment carry it {mq}, {ot}", RH + " + " + RJ); need(L, f"In each individual all {len(hh)} PacBio high-fidelity (HiFi) reads across the segment carry it {mq}, {ot}", RH + " + " + RJ)
    need(L, f"(HG01884: {ks['HG01956']['kmers_seen']} of {ks['HG01956']['n_specific_kmers']} specific {k}-mers in the mother, {ks['HG01885']['kmers_seen']} in the father, HG03239: {kc['HG03238']['fragments_with_a_and_b']} read pairs joining the block to its flank in the mother, {kc['HG03237']['fragments_with_a_and_b']} in the father)", KS + " + " + KC)
    need(P, f"(HG01884: {ks['HG01956']['kmers_seen']} of {ks['HG01956']['n_specific_kmers']} specific {k}-mers in the mother, {ks['HG01885']['kmers_seen']} in the father, HG03239: {kc['HG03238']['fragments_with_a_and_b']} read pairs joining the block to its 10p flank in the mother, {kc['HG03237']['fragments_with_a_and_b']} in the father)", KS + " + " + KC)
    need(P, f"in {A.WORD[len(TRIO)]} families a converted segment passes from mother to child", KS + " + " + KC); need(P, f"the {A.WORD[len(TRIO)]} converted segments that the children inherited from their mothers", KS + " + " + KC)

    # minimap2 realignment of sampled events (paper_prep/_brainstorming/final33_realign, seed 20261127)
    RE = "paper_prep/_brainstorming/final33_realign/realign.events.tsv"; fl_ = {(r["target"], r["start"], r["end"]): r["flagger"] for r in ev}; rr = A.tsv(RE)
    sg = [r for r in rr if r["stratum"] != "nonsig"]; fact("every realigned significant event is in the Flagger event table", all((r["target"], r["start"], r["end"]) in fl_ for r in sg), RE)
    cln = [r for r in sg if fl_[(r["target"], r["start"], r["end"])] == "clean"]; ok = lambda r: r["reproduced"] in ("1", "True", "yes", "REPRODUCED"); kn = lambda s: (sum(ok(r) for r in cln if r["stratum"] == s), sum(r["stratum"] == s for r in cln))
    def wilson(k, n, z=1.96):
        p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return c - h, c + h
    (k1, n1_), (k2, n2_) = kn("sig_one"), kn("sig_shared"); kt, nt = k1 + k2, n1_ + n2_; wl, wh = wilson(kt, nt); CI = A.lit("95", E[4])
    need(L, f"and {k1} of {n1_} events found in one individual and {k2} of {n2_} shared events reappear ({kt} of {nt}, {kt / nt * 100:.0f}%, {CI}% confidence interval, CI, {wl * 100:.0f}-{wh * 100:.0f}%)", RE + " + " + D + "sites.sig.flagger_events.tsv.xz")
    # HiFi support of the 30 sampled significant events (28 outside Flagger calls)
    ss = {}
    for kind in ("singleton", "shared"):
        smp = [l.rstrip("\n").split("\t") for l in A.raw(HS + f"sample.sites_{kind}.tsv").splitlines()]; ss[kind] = smp
    scores = {(m.group(1), int(m.group(2))): int(m.group(3)) for m in re.finditer(r"sites/(singleton|shared) (\d+)\.tsv disc=(\d+)", sc)}
    win0 = {}
    for r in ev:
        mm_ = re.match(r"^(.+):(\d+)-\d+_(chr\w+)$", r["target"]); win0.setdefault((mm_.group(1), r["arm"], int(r["start"]) + int(mm_.group(2)) - 1, int(r["end"]) + int(mm_.group(2)) - 1), []).append(r["flagger"])
    samp = [(kind, i + 1, win0.get((x[5], x[3], int(x[6]), int(x[7])))) for kind, rows_ in ss.items() for i, x in enumerate(rows_)]
    fact("each of the sampled events matches exactly one event of the table", all(c and len(c) == 1 for _, _, c in samp), HS + "sample.sites_*.tsv")
    clean_s = [(k_, i) for k_, i, c in samp if c[0] == "clean"]; flag_s = [(k_, i) for k_, i, c in samp if c[0] != "clean"]
    ccov = [x for x in clean_s if sdep[("sites",) + x][1] >= MINR]; cok = [x for x in ccov if scores[x] == 0]; cbad = [scores[x] for x in ccov if scores[x] > 0]
    fact("one covered event outside Flagger calls has discordant columns", len(cbad) == len(ccov) - len(cok) == 1, HS + "score.txt")
    dis = [scores[x] for x in flag_s if scores[x] > 0]; fact("one of the two events inside Flagger calls has discordant columns", len(dis) == 1 and len(flag_s) == 2, HS + "score.txt")
    need(L, f"In a random sample of {len(samp)} significant events drawn before the Flagger filter ({len(ss['singleton'])} in one individual and {len(ss['shared'])} shared), at least {W[MINR]} HiFi reads with mapping quality of at least {MQ} cover {len(ccov)} of the {len(clean_s)} events outside Flagger calls, and in {len(cok)} of them no position disagrees with the assembly ({cbad[0]} positions in the other)",
         HS + "score.txt + " + D + "sites.sig.flagger_events.tsv.xz")
    need(L, f"Of the {W[len(flag_s)]} events inside Flagger calls, one has {dis[0]} disagreeing columns and no read spanning it, and the Flagger filter removes both", HS + "score.txt")
    need(L, f"In {bcov} of the {nb_} tracts we sampled ({nb[('bins', 'singleton')][1]} in one individual and {nb[('bins', 'shared')][1]} shared, final PHR set), at least {W[MINR]} HiFi reads with mapping quality of at least {MQ} cover the tract and at no position do they disagree with the assembly, and {100 - fl * 100:.1f}% of tracts avoid regions that assembly quality control flags", HS + "score.txt + " + D + "all.flagger.tsv")
    # planted tracts
    PL, PW = D + "planted_sites.tsv", D + "planted_sites.positions.tsv"; pl = A.tsv(PL); pw = {r["window"]: int(r["positions_separating_the_two_arms"]) for r in A.tsv(PW)}; K15 = {r["ChromArm"].replace("_p", "_parm").replace("_q", "_qarm"): r["Community"] for r in A.tsv("data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv")}
    cw = lambda w: K15[re.match(r"(chr\w+?_[pq]arm)_from_", w)[1]]; kk = lambda r: (r["window"], r["donor"], r["length"], r["subst"]); fact("the base-level scan ran on the planted segments of the 2 kb scan", sorted(map(kk, pl)) == sorted(map(kk, A.tsv(D + "planted_tracts.tsv"))), PL)
    blind = sorted({cw(w) for w, n in pw.items() if n == 0}, key=lambda c: int(c[1:])); fact("in the flanks of these two communities no position separates the arms, and in every other flank some do", all((n == 0) == (cw(w) in blind) for w, n in pw.items()) and len(blind) == 2 and set(pw) == {r["window"] for r in pl}, PW)
    fre = [r for r in pl if r["before"] == "0"]; ou, in_ = [r for r in fre if cw(r["window"]) not in blind], [r for r in fre if cw(r["window"]) in blind]; hit_ = lambda v, k="any_donor": sum(r[k] == "1" for r in v); bl_ = lambda k: [r for r in ou if int(r["length"]) == 1000 * k]; fact("the three lengths hold every free segment outside the two communities, and none is found inside them", sum(len(bl_(k)) for k in (2, 10, 25)) == len(ou) and hit_(in_) == 0, PL)
    need(L, f"We ran the base-level scan, before the {A.lit('three', E[4])} controls above, on the {len(pw)} flanks with {len(pl)} planted segments of another arm (Methods). Outside {blind[0]} and {blind[1]} it finds a tract at {hit_(ou)} of the {len(ou)} segments planted where it found none before planting ({hit_(bl_(2))} of {len(bl_(2))} of {A.lit('2', E[4])} kb, {hit_(bl_(10))} of {len(bl_(10))} of {A.lit('10', E[4])} kb and {hit_(bl_(25))} of {len(bl_(25))} of {A.lit('25', E[4])} kb), {hit_(ou, 'found')} of them with the planted donor arm. In {blind[0]} and {blind[1]} it finds none of {len(in_)}, because in these flanks no position separates the copies of the two arms by the rule of the scan", PL + " + " + PW)

    # ---- telomere length
    tl = D + "telomere_length_by_end.log"; nt_ = A.grab(tl, r"adjacent telomere interval: (\d+);", int); nn = A.grab(tl, r"without: (\d+)", int)
    fact("every final window has an adjacent telomere interval", nt_ == n_win and nn == 0, tl)
    need(P, f"called next to each of the {nt_:,} windows (all windows have one)", tl)

    # ---- numbers that are not data: conventions, layout, quoted values
    for ph in ("(vertical line, 1.0, copies as similar as alleles)", "A value of 1.0 indicates no internal cohesion", "and 1.0 means non-homologous copies are as similar as alleles",
               "The dotted line marks a ratio of 1,", "R=1 is complete mixing"):
        A.exempt(P, ph, E[4])
    # layout of the LaTeX figure environments that follow the legends (panel-letter positions and widths of overpic), not data
    for ph in ("\\includegraphics[scale=1]fig/ExtendedDataFigures/ED_Fig6_telomere_profile.pdf",
               "\\fivesw[1]\\textcolor[HTML]#1\\rule[-0.2ex]2.2ex1.9ex% \\makebox[\\linewidth][l]% \\beginoverpic[width=135pt]fig/MainFigures/Fig5A_pedigree.pdf% \\put(1,60.7)\\textbf\\large\\sffamily a\\endoverpic\\hfill "
               "\\beginoverpic[width=195pt]fig/MainFigures/Fig5B_zoom9q3q.pdf% \\put(-3.5,42)\\textbf\\large\\sffamily b\\endoverpic\\\\[9pt] \\beginoverpic[width=\\linewidth]fig/MainFigures/ED7C_paternal_corrected.png% \\put(0.4,17.0)",
               "width=0.86\\linewidth]fig/MainFigures/ED1a_C1_chr4q.png% \\put(-4,13)\\textbf\\large\\sffamily a\\endoverpic\\\\[1pt] \\makebox[\\linewidth][r]\\includegraphics[width=0.86\\linewidth]fig/MainFigures/ED1a_C1_chr10q.png\\\\[5pt] "
               "\\makebox[\\linewidth][r]\\beginoverpic[width=0.86\\linewidth]fig/MainFigures/ED1b_C2_chr10p.png% \\put(-4,11)\\textbf\\large\\sffamily b\\endoverpic\\\\[1pt] \\makebox[\\linewidth][r]\\includegraphics[width=0.86\\linewidth]fig/MainFigures/ED1b_C2_chr18p.png\\\\[5pt] "
               "\\makebox[\\linewidth][r]\\beginoverpic[width=0.86\\linewidth]fig/MainFigures/ED1c_C11_chr5q.png% \\put(-4,49)\\textbf\\large\\sffamily c\\endoverpic\\\\[1pt] \\makebox[\\linewidth][r]\\includegraphics[width=0.86\\linewidth]fig/MainFigures/ED1c_C11_chr6q.png"):
        A.exempt(P, ph, E[0])
