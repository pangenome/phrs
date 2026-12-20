"""Telomere profile per pair of arms (abstract sentence on the ratio toward the telomere).
Source: data/audit_sources/terra/telomere_profile_arm_pairs.summary.tsv, written by scripts/ci/telomere_profile_arm_pairs.py
from the per-base table of all 18,794 flanks (job 2995512)."""
import csv
from decimal import Decimal, ROUND_HALF_UP


def run(A):
    G, P = "telomere_pairs", A.PAPER
    SUM = "data/audit_sources/terra/telomere_profile_arm_pairs.summary.tsv"
    q = lambda x, d: str(Decimal(x).quantize(Decimal(1).scaleb(-d), ROUND_HALF_UP))
    z = {r["zone_kb"]: r for r in csv.DictReader(open(A.ROOT / SUM), delimiter="\t")}
    cut = max(int(k.split("-")[1]) for k in z if k.startswith("0-") and f"{k.split('-')[1]}-500" in z)  # the tip zone 0-CUT that has a matching rest zone CUT-500
    tip, rest = z[f"0-{cut}"], z[f"{cut}-500"]
    A.need(G, P, f"divergence relative to alleles falls toward the telomere (median ratio {q(rest['ratio_median'], 1)} beyond {cut} kb and {q(tip['ratio_median'], 1)} within {cut} kb)", SUM)
    both, low = int(tip["pairs_also_in_10_500"]), int(tip["ratio_below_own_10_500"])
    A.fact(G, "the ratio within 10 kb is below the ratio beyond 10 kb in more than 90% of the pairs of arms measured in both zones", low > 0.9 * both, SUM)
    A.fact(G, "allelic divergence is higher within 10 kb than beyond in more than 90% of those pairs of arms (the ratio falls mostly because allelic divergence rises)", int(tip["allelic_below_own_10_500"]) < 0.1 * both, SUM)
    A.fact(G, "paralogous divergence is lower within 10 kb in fewer than 60% of those pairs, so the text does not say that paralogous copies become more alike in absolute terms", int(tip["paralogous_below_own_10_500"]) < 0.6 * both, SUM)
