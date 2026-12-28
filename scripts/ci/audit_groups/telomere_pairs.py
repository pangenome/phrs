"""Telomere profile per pair of arms (abstract and Results sentences on the ratio toward the telomere).
Sources in data/audit_sources/terra/: telomere_profile_arm_pairs.{both,arms}.tsv, written by
scripts/ci/telomere_profile_arm_pairs.py from the per-base table of all 18,794 flanks (job 2995512), and
sim_dupnull.arm_pairs.tsv.xz, written by scripts/ci/sim_null_arm_pairs.py from the simulated replicates."""
import ast, csv, lzma, re, statistics as st
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP


def run(A):
    G, P, D = "telomere_pairs", A.PAPER, "data/audit_sources/terra/"
    BOTH, ARMS, SIM, PY = D + "telomere_profile_arm_pairs.both.tsv", D + "telomere_profile_arm_pairs.arms.tsv", D + "sim_dupnull.arm_pairs.tsv.xz", "scripts/ci/telomere_profile_arm_pairs.py"
    q = lambda x, d: str(Decimal(str(x)).quantize(Decimal(1).scaleb(-d), ROUND_HALF_UP))
    tab = lambda f: list(csv.DictReader(open(A.ROOT / f), delimiter="\t"))
    b = {r["paralogous_divergence_beyond_10kb"]: r for r in tab(BOTH)}; al, lo, hi = b["all"], b["below_1pct"], b["2pct_or_more"]
    src = open(A.ROOT / PY).read(); cut = int(re.search(r'\["0-(\d+)"\] if hi <= \1', src).group(1)); minkb = int(re.search(r'"--min-bp", type=int, default=(\d+)', src).group(1)) // 1000
    c1, c2 = (int(x) for x in re.search(r'\("below_1pct", 0, (\d+)\), .*\("2pct_or_more", (\d+),', src).groups())
    A.fact(G, "the class names of the table are the cuts of the script (below 1%, 2% or more)", (c1, c2) == (1, 2), PY)
    rt, rb = q(al["ratio_median_within_10kb"], 1), q(al["ratio_median_beyond_10kb"], 1)
    A.need(G, P, f"divergence relative to alleles falls toward the telomere (median ratio {rb} beyond {cut} kb and {rt} within {cut} kb)", BOTH)
    A.need(G, P, f"Where copies differ by {c2}% or more in the interior, the terminal {cut} kb are less divergent in {hi['paralogous_lower_within']} of {hi['arm_pairs']} pairs of arms", BOTH)
    A.need(G, P, "In the most divergent pairs of arms, terminal sequence was copied between chromosomes after the interior was duplicated", BOTH)
    A.need(G, P, f"the paralogous/allelic ratio is lower within {cut} kb of the telomere than beyond in {al['ratio_lower_within']} of the {al['arm_pairs']} pairs of arms with at least {minkb} kb aligned in both zones (median {rt} within and {rb} beyond", BOTH)
    A.need(G, P, f"paralogs are {rt}-fold more diverged than alleles within {cut} kb of the telomere, against {rb}-fold beyond", BOTH)
    arms = tab(ARMS); t, r = [float(x["allelic_pct_within_10kb"]) for x in arms], [float(x["allelic_pct_beyond_10kb"]) for x in arms]
    A.need(G, P, f"Allelic divergence is higher within {cut} kb than beyond in {sum(x > y for x, y in zip(t, r))} of {len(arms)} arms (median {q(st.median(t), 2)}% against {q(st.median(r), 2)}%)", ARMS)
    A.need(G, P, f"in the {lo['arm_pairs']} pairs below {c1}% beyond {cut} kb it rises by a median of {q(lo['paralogous_change_median_points'], 2)} percentage points, as allelic divergence does ({q(lo['allelic_change_median_points'], 2)}), and in the {hi['arm_pairs']} pairs at {c2}% or more it falls by {q(-Decimal(hi['paralogous_change_median_points']), 2)} points and is lower within {cut} kb in {hi['paralogous_lower_within']}", BOTH)
    TP = D + "telomere_profile_arm_pairs.pairs.tsv.xz"; z_ = defaultdict(dict)  # one row per pair of arms and zone: what the ratio within 10 kb would be if paralogous divergence rose by as much as allelic divergence
    for x in csv.DictReader(lzma.open(A.ROOT / TP, "rt"), delimiter="\t"):
        if x["zone_kb"] in ("0-10", "10-500"): z_[x["arm_1"], x["arm_2"]][x["zone_kb"]] = (float(x["paralogous_divergence_pct"]), float(x["allelic_divergence_pct"]))
    both_ = [v for v in z_.values() if len(v) == 2]; ex_ = [((v["10-500"][0] + v["0-10"][1] - v["10-500"][1]) / v["0-10"][1], v["0-10"][0] / v["0-10"][1]) for v in both_]; A.fact(G, "the expectation uses the pairs of arms with both zones", len(ex_) == int(al["arm_pairs"]), TP)
    A.need(G, P, f"Had the paralogous divergence of each pair of arms risen within {cut} kb by as many percentage points as its allelic divergence, the median ratio there would be {q(st.median(e for e, _ in ex_), 1)}, and in {sum(o < e for e, o in ex_)} of the {len(ex_)} pairs the ratio lies below the value expected for that pair", TP)
    sim, ex = [], []  # one row per simulated pair of arms (sim_null_arm_pairs.py): no exchange, and complete exchange in the first 20 kb as positive control
    for x in csv.DictReader(lzma.open(A.ROOT / SIM, "rt"), delimiter="\t"): (ex if x["replicate"].startswith("tipexchange.") else sim).append(x)
    far = lambda rows: [x for x in rows if x["measured"] == "1" and float(x["paralogous_pct_beyond"]) >= c2]
    drop = lambda rows: sum(float(x["paralogous_pct_beyond"]) - float(x["paralogous_pct_within"]) >= PT for x in rows); PT = 1  # fall in percentage points
    fs, fx_ = far(sim), far(ex); hir = [v for v in both_ if v["10-500"][0] >= c2]; hid = sum(v["10-500"][0] - v["0-10"][0] >= PT for v in hir)
    A.fact(G, "the pairs of the data at 2% or more are those of the summary table", len(hir) == int(hi["arm_pairs"]), TP + " + " + BOTH)
    A.fact(G, "positive control: with complete exchange near the telomere every simulated pair measured at 2% or more falls by 1 point or more", len(fx_) > 0 and drop(fx_) == len(fx_), SIM)
    fall = f"In simulations of a single duplication followed by independent substitution, paralogous divergence is lower within {cut} kb by {PT} percentage point or more in {drop(fs)} of {len(fs):,} pairs of arms that differ by {c2}% or more beyond {cut} kb, against {hid} of the {len(hir)} in the data."
    A.need(G, P, fall, SIM + " + " + TP)
    LT = A.LETTER; A.need(G, LT, f"the median ratio is {rt} within {cut} kb of the telomere and {rb} beyond, and it is lower within {cut} kb in {al['ratio_lower_within']} of the {al['arm_pairs']} pairs of arms with at least {minkb} kb aligned in both zones", BOTH)
    A.need(G, LT, f"In the {hi['arm_pairs']} pairs of arms that differ by {c2}% or more beyond {cut} kb, the terminal {cut} kb are less divergent in {hi['paralogous_lower_within']}", BOTH)
    A.need(G, LT, fall, SIM + " + " + TP)
    A.need(G, LT, f"(ratio of each arm within and beyond {cut} kb of the telomere)", PY)
    A.fact(G, "in the pairs below 1% paralogous divergence is lower within 10 kb in a minority, so the text claims copying only for the pairs at 2% or more", int(lo["paralogous_lower_within"]) < 0.5 * int(lo["arm_pairs"]) and int(hi["paralogous_lower_within"]) > 0.9 * int(hi["arm_pairs"]), BOTH)

    # ---- Fig. 4c legend: the curves the figure script draws from the per-pair table
    FIG, PAIRS, SUMM, FIX, K15 = "paper_prep/figures/fig5_concerted/figure_fig5_concerted.py", D + "telomere_profile_arm_pairs.pairs.tsv.xz", D + "telomere_profile_arm_pairs.summary.tsv", D + "telomere_profile_arm_pairs.fixed.tsv", "data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"
    fsrc = open(A.ROOT / FIG).read(); zones = ast.literal_eval(re.search(r"ZONES = (\(.*?\))", fsrc).group(1))
    minbins = int(re.search(r"if len\(v\) >= (\d+): ax\.plot\(\[mid\(b\)", fsrc).group(1)); minpairs = int(re.search(r"if len\(vals\) >= (\d+): mx\.append", fsrc).group(1))
    clab = ast.literal_eval(re.search(r"CLAB = (\{.*?\})", fsrc, re.S).group(1)); comm = {r["ChromArm"]: r["Community"] for r in tab(K15)}
    prof = defaultdict(set)
    for x in csv.DictReader(lzma.open(A.ROOT / PAIRS, "rt"), delimiter="\t"):
        if x["zone_kb"] not in zones: prof[(x["arm_1"], x["arm_2"])].add(x["zone_kb"])
    perbin = defaultdict(int)
    for v in prof.values():
        for z in v: perbin[z] += 1
    A.fact(G, "the median of Fig. 4c is drawn in every bin (each has at least the minimum number of pairs of the figure script)", min(perbin.values()) >= minpairs, FIG + " + " + PAIRS)
    A.fact(G, "the pairs per bin of the figure are the arm_pairs of the summary table", all(int(x["arm_pairs"]) == perbin[x["zone_kb"]] for x in tab(SUMM) if x["zone_kb"] not in zones), SUMM)
    ncomm = {c: sum(comm.get(a1) == c == comm.get(a2) for a1, a2 in prof) for c in clab}; W = A.WORD
    by = defaultdict(list)
    for c, n in ncomm.items(): by[n].append(c)
    A.fact(G, "the community pair counts fall in the four groups the legend names", sorted(by) == sorted({ncomm["C7"], ncomm["C3"], ncomm["C8"], ncomm["C1"]}) and by[ncomm["C3"]] == ["C3", "C11"] and sorted(by[ncomm["C1"]]) == ["C1", "C14", "C15"], FIG + " + " + K15)
    A.need(G, P, f"one curve for each of the {sum(len(v) >= minbins for v in prof.values())} pairs of arms with a ratio in at least {W[minbins]} bins (grey), the median over the pairs with a ratio in each bin (black, {max(perbin.values())} to {min(perbin.values())} pairs per bin), and for {W[len(clab)]} communities the median over the pairs of arms inside the community (coloured; {ncomm['C7']} pairs in C7, {ncomm['C3']} in C3 and C11, {ncomm['C8']} in C8 and {ncomm['C1']} in C1, C14 and C15)", FIG + " + " + PAIRS)
    fx = tab(FIX); upto = int(re.search(r"if bins\[z\]\[1\] <= (\d+)\]", src).group(1)); top = max(fx, key=lambda x: float(x["ratio_median"]))
    rb_ = defaultdict(dict)
    for x in csv.DictReader(lzma.open(A.ROOT / PAIRS, "rt"), delimiter="\t"): rb_[(x["arm_1"], x["arm_2"])][x["zone_kb"]] = float(x["ratio"]) if x["zone_kb"] not in zones else None
    fine_ = {z for v in rb_.values() for z in v if z not in zones and int(z.split("-")[1]) <= upto}; full_ = [v for v in rb_.values() if fine_ <= set(v)]; far_ = [v for v in full_ if top["zone_kb"] in v]; z0, z1 = fx[0]["zone_kb"], top["zone_kb"]
    A.fact(G, "the pairs with every bin and the farthest bin of the largest median are as many as the fixed-set table says", (len(full_), len(far_)) == (int(fx[0]["arm_pairs_of_the_fixed_set"]), int(top["arm_pairs_of_the_fixed_set"])), PAIRS + " + " + FIX)
    A.need(G, P, f"over the {len(far_)} pairs with a ratio in every bin to {upto} kb and at {z1} kb the median rises from {q(st.median(v[z0] for v in far_), 1)} at {z0} kb to {q(st.median(v[z1] for v in far_), 1)} at {z1} kb", PAIRS)

    # ---- Methods: the counting of Fig. 4c and the simulations
    PB, SIMPY, SIMJOB = "scripts/ci/divergence_by_distance_per_base.py", "scripts/ci/sim_duplication_null.py", "scripts/final33_reruns/sim_dupnull_array.sbatch"
    pb = open(A.ROOT / PB).read(); step, fine = (int(x) // 1000 for x in re.search(r"BINS = \[\(i, i \+ (\d+)\) for i in range\(0, (\d+), \d+\)\]", pb).groups())
    offmax = max(ast.literal_eval(re.search(r"^OFF = (\(.*?\))", pb, re.M).group(1))) // 1000
    A.fact(G, "the same-distance columns the profile sums are the offset classes below the largest offset cut of the per-base script", "500_1999" in src and "off_ge2000" not in src.split("par, alle")[0], PY + " + " + PB)
    A.need(G, P, f"in bins of distance from the telomere ({step} kb bins to {fine} kb, coarser beyond), in records whose query and target lie within {offmax} kb of the same distance, divided paralogous by allelic divergence per pair of arms and bin (at least {minkb} kb aligned in each)", PB + " + " + PY)
    sp, sj = open(A.ROOT / SIMPY).read(), open(A.ROOT / SIMJOB).read()
    nh, ln = int(re.search(r'"--n", type=int, default=(\d+)', sp).group(1)), int(re.search(r'"--length", type=int, default=(\d+)', sp).group(1)) // 1000
    npj = int(re.search(r"--pairs (\d+)", sj).group(1)); reps = defaultdict(int)
    for x in sim: reps[x["theta"], x["replicate"]] += 1
    A.fact(G, "the job passes neither --n nor --length, so the simulator defaults hold, no replicate has more pairs of arms than the job simulates, and no pair is there twice", "--n " not in sj and "--length" not in sj and max(reps.values()) == npj and len({(x["theta"], x["replicate"], x["arm_1"], x["arm_2"]) for x in sim}) == len(sim), SIMJOB + " + " + SIM)
    A.fact(G, "every replicate without exchange was run with both mutation rates", {(t, r.split(".", 1)[1]) for t, r in reps if r.startswith("uniform.")} == {(t, r.split(".", 1)[1]) for t, r in reps if r.startswith("tipmu.")}, SIM)
    rg = lambda v, d: (q(min(v), d), q(max(v), d)); sp_, sa_ = [float(x["paralogous_pct_beyond"]) for x in fs], [float(x["allelic_pct_beyond"]) for x in fs]; rp_, ra_ = [v["10-500"][0] for v in hir], [v["10-500"][1] for v in hir]
    A.fact(G, "the simulated pairs span the divergence of the real ones (between the arms and between copies of one arm)", min(sp_) <= min(rp_) and max(sp_) >= max(rp_) and min(sa_) <= min(ra_) and max(sa_) >= max(ra_), SIM + " + " + TP)
    A.need(G, P, f"We simulated pairs of arms with {nh} haplotypes each ({ln} kb, substitutions only) after one duplication without exchange, with a uniform mutation rate or with the rate raised near the telomere, {npj} pairs in each of {len(reps)} replicates, and aligned and counted them as the real data", SIMPY + " + " + SIMJOB + " + " + SIM)
    A.need(G, P, f"The {len(fs):,} simulated pairs that differ by {c2}% or more span the divergence of the {len(hir)} real ones beyond {cut} kb ({rg(sp_, 1)[0]} to {rg(sp_, 1)[1]}% between the arms against {rg(rp_, 1)[0]} to {rg(rp_, 1)[1]}%, and {rg(sa_, 2)[0]} to {rg(sa_, 2)[1]}% between copies of one arm against {rg(ra_, 2)[0]} to {rg(ra_, 2)[1]}%)", SIM + " + " + TP)
