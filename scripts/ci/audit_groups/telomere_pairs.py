"""Telomere profile per pair of arms (abstract and Results sentences on the ratio toward the telomere).
Sources in data/audit_sources/terra/: telomere_profile_arm_pairs.{both,arms}.tsv, written by
scripts/ci/telomere_profile_arm_pairs.py from the per-base table of all 18,794 flanks (job 2995512), and
sim_dupnull_rep100.arm_pairs.tsv, written by scripts/ci/sim_null_arm_pairs.py from the 300 simulated replicates."""
import csv, re, statistics as st
from decimal import Decimal, ROUND_HALF_UP


def run(A):
    G, P, D = "telomere_pairs", A.PAPER, "data/audit_sources/terra/"
    BOTH, ARMS, SIM, PY = D + "telomere_profile_arm_pairs.both.tsv", D + "telomere_profile_arm_pairs.arms.tsv", D + "sim_dupnull_rep100.arm_pairs.tsv", "scripts/ci/telomere_profile_arm_pairs.py"
    q = lambda x, d: str(Decimal(str(x)).quantize(Decimal(1).scaleb(-d), ROUND_HALF_UP))
    tab = lambda f: list(csv.DictReader(open(A.ROOT / f), delimiter="\t"))
    b = {r["paralogous_divergence_beyond_10kb"]: r for r in tab(BOTH)}; al, lo, hi = b["all"], b["below_1pct"], b["2pct_or_more"]
    src = open(A.ROOT / PY).read(); cut = int(re.search(r'\["0-(\d+)"\] if hi <= \1', src).group(1)); minkb = int(re.search(r'"--min-bp", type=int, default=(\d+)', src).group(1)) // 1000
    c1, c2 = (int(x) for x in re.search(r'\("below_1pct", 0, (\d+)\), .*\("2pct_or_more", (\d+),', src).groups())
    A.fact(G, "the class names of the table are the cuts of the script (below 1%, 2% or more)", (c1, c2) == (1, 2), PY)
    rt, rb = q(al["ratio_median_within_10kb"], 1), q(al["ratio_median_beyond_10kb"], 1)
    A.need(G, P, f"divergence relative to alleles falls toward the telomere (median ratio {rb} beyond {cut} kb and {rt} within {cut} kb)", BOTH)
    A.need(G, P, f"Where copies differ by {c2}% or more in the interior, the terminal {cut} kb are less divergent in {hi['paralogous_lower_within']} of {hi['arm_pairs']} pairs of arms", BOTH)
    A.need(G, P, f"the paralogous/allelic ratio is lower within {cut} kb of the telomere than beyond in {al['ratio_lower_within']} of the {al['arm_pairs']} pairs of arms with at least {minkb} kb aligned in both zones (median {rt} within and {rb} beyond", BOTH)
    arms = tab(ARMS); t, r = [float(x["allelic_pct_within_10kb"]) for x in arms], [float(x["allelic_pct_beyond_10kb"]) for x in arms]
    A.need(G, P, f"Allelic divergence is higher within {cut} kb than beyond in {sum(x > y for x, y in zip(t, r))} of {len(arms)} arms (median {q(st.median(t), 2)}% against {q(st.median(r), 2)}%)", ARMS)
    A.need(G, P, f"in the {lo['arm_pairs']} pairs below {c1}% beyond {cut} kb it rises by a median of {q(lo['paralogous_change_median_points'], 2)} percentage points, as allelic divergence does ({q(lo['allelic_change_median_points'], 2)}), and in the {hi['arm_pairs']} pairs at {c2}% or more it falls by {q(-Decimal(hi['paralogous_change_median_points']), 2)} points and is lower within {cut} kb in {hi['paralogous_lower_within']}", BOTH)
    sim = [x for x in tab(SIM) if x["scenario"] != "tipexchange"]; npairs = {int(x["arm_pairs"]) for x in sim}
    A.fact(G, "the no-exchange simulations are 200 replicates (uniform and tipmu, 100 each) with the same number of arm pairs", len(sim) == 200 and len(npairs) == 1, SIM)
    A.need(G, P, f"In simulations of a single duplication followed by independent substitution the ratio is lower within {cut} kb in at most {max(int(x['ratio_lower_within_10kb']) for x in sim)} of {npairs.pop()} pairs of arms", SIM)
    ex = [x for x in tab(SIM) if x["scenario"] == "tipexchange"]
    A.fact(G, "positive control: with complete exchange near the telomere the ratio is lower within 10 kb in every simulated pair of arms, in every replicate", all(x["ratio_lower_within_10kb"] == x["arm_pairs"] for x in ex) and len(ex) == 100, SIM)
    A.fact(G, "in the pairs below 1% paralogous divergence is lower within 10 kb in a minority, so the text claims copying only for the pairs at 2% or more", int(lo["paralogous_lower_within"]) < 0.5 * int(lo["arm_pairs"]) and int(hi["paralogous_lower_within"]) > 0.9 * int(hi["arm_pairs"]), BOTH)
