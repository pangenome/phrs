#!/usr/bin/env python3
"""Paralogous and allelic divergence within and beyond 10 kb of the telomere, one row per pair of arms, with the counting rule of
telomere_profile_arm_pairs.py (records with offset below 2 kb, both directions summed, beyond = 10 to 500 kb), for the simulated
ends without exchange (sim_dupnull_array.sbatch) and, as a check, for the real table.
INPUT: tables of divergence_by_distance_per_base.py with rows per query arm (.tsv or .tsv.xz).
OUTPUT (stdout): replicate, pair of arms, aligned bases and divergence (percent) of the paralogous and allelic copies in both zones,
measured = 1 when paralogous and allelic bases are at least 100 kb in both zones. usage: sim_null_arm_pairs.py NAME=TABLE ... > OUT.tsv"""
import csv, lzma, sys
from collections import defaultdict
M = ("match_off_lt50", "match_off_50_499", "match_off_500_1999"); X = tuple("mis" + m for m in M)
print("replicate\tarm_1\tarm_2\tparalogous_bp_within\tparalogous_pct_within\tallelic_bp_within\tallelic_pct_within\tparalogous_bp_beyond\tparalogous_pct_beyond\tallelic_bp_beyond\tallelic_pct_beyond\tmeasured")
for name, path in (a.split("=", 1) for a in sys.argv[1:]):
    par, al = defaultdict(lambda: [0, 0]), defaultdict(lambda: [0, 0])
    for r in csv.DictReader((lzma.open if path.endswith(".xz") else open)(path, "rt"), delimiter="\t"):
        if r["arm"] == "ALL" or r["query_arm"] == "ALL" or r["sat_class"] != "any": continue
        z = int(r["bin_kb"].split("-")[1]) <= 10; o = al[r["arm"], z] if r["class"] == "allelic" else par[tuple(sorted((r["arm"], r["query_arm"]))), z]
        o[0] += sum(int(r[k]) for k in M); o[1] += sum(int(r[k]) for k in X)
    n = k = 0
    for pair in sorted({p for p, _ in par}):
        v = []
        for z in (True, False): v += [par[pair, z], [sum(al[a, z][i] for a in pair) for i in (0, 1)]]
        ok = all(sum(x) >= 100000 for x in v) and v[1][1] > 0 and v[3][1] > 0; n += 1; k += ok
        print(name, *pair, *(y for x in v for y in (sum(x), f"{100 * x[1] / sum(x):.4f}" if sum(x) else "NA")), int(ok), sep="\t")
    print(f"{name}: {n} pairs of arms, {k} measured in both zones", file=sys.stderr)
