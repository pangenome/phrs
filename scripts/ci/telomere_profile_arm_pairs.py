#!/usr/bin/env python3
"""Paralogous/allelic divergence ratio against distance from the telomere, one value per pair of arms.

INPUT: the per-base table of divergence_by_distance_per_base.py with rows per query arm
(data/audit_sources/terra/divergence_by_distance_byquery.tsv.xz). Only records in which the two flanks are at the same
distance from their telomeres (offset below 2 kb) count.
For every unordered pair of arms X, Y on different chromosomes and every zone: paralogous divergence = mismatches / (matches +
mismatches) summed over both directions (target X query Y, target Y query X); allelic divergence = the same sum over the allelic
rows of X and of Y; ratio = paralogous / allelic. A pair counts in a zone when the paralogous and the allelic sums each have at
least --min-bp aligned bases there. Zones: every bin of the table, and 0-10 kb, 2-10 kb, 10-500 kb.
OUTPUT: OUT.pairs.tsv (one row per arm pair and zone), OUT.summary.tsv (per zone: arm pairs, median and quartiles of the
paralogous divergence, the allelic divergence and the ratio, and for the tip zones the number of pairs whose value is below
their own 10-500 kb value). Log to stderr.
usage: telomere_profile_arm_pairs.py TABLE.tsv.xz OUT [--min-bp 100000]"""
import argparse, csv, lzma, statistics as st, sys, time
from collections import defaultdict
ap = argparse.ArgumentParser(); ap.add_argument("table"); ap.add_argument("out"); ap.add_argument("--min-bp", type=int, default=100000); a = ap.parse_args()
log = lambda s: print(f"[{time.strftime('%F %T %Z')}] {s}", file=sys.stderr, flush=True)
log(f"input {a.table}, out {a.out}, min aligned bases per pair and zone {a.min_bp}")
M = ("match_off_lt50", "match_off_50_499", "match_off_500_1999"); X = ("mismatch_off_lt50", "mismatch_off_50_499", "mismatch_off_500_1999")
par, alle, bins, n = defaultdict(lambda: [0, 0]), defaultdict(lambda: [0, 0]), {}, 0
chrom = lambda arm: arm.rsplit("_", 1)[0]
for r in csv.DictReader(lzma.open(a.table, "rt"), delimiter="\t"):
    if r["arm"] == "ALL" or r["query_arm"] == "ALL" or r["sat_class"] != "any": continue
    n += 1; lo, hi = map(int, r["bin_kb"].split("-")); bins[r["bin_kb"]] = (lo, hi)
    m, x = sum(int(r[k]) for k in M), sum(int(r[k]) for k in X)
    zones = [r["bin_kb"]] + (["0-10"] if hi <= 10 else ["10-500"]) + (["2-10"] if 2 <= lo and hi <= 10 else [])
    for z in zones:
        if r["class"] == "allelic":
            if r["arm"] != r["query_arm"]: raise SystemExit(f"FATAL: allelic row with two arms {r['arm']} {r['query_arm']}")
            o = alle[(r["arm"], z)]
        else:
            if chrom(r["arm"]) == chrom(r["query_arm"]): raise SystemExit(f"FATAL: paralog row on one chromosome {r['arm']} {r['query_arm']}")
            o = par[(tuple(sorted((r["arm"], r["query_arm"]))), z)]
        o[0] += m; o[1] += x
log(f"rows used {n}, bins {len(bins)}, arm pairs with paralogous bases {len({k[0] for k in par})}, arms with allelic bases {len({k[0] for k in alle})}")
ZONES = sorted(bins, key=lambda b: bins[b]) + ["0-10", "2-10", "10-500"]
val, kept, dropped = defaultdict(dict), defaultdict(int), defaultdict(int)
with open(a.out + ".pairs.tsv", "w") as f:
    f.write("arm_1\tarm_2\tzone_kb\tparalogous_bp\tparalogous_divergence_pct\tallelic_bp\tallelic_divergence_pct\tratio\n")
    for (pair, z), (m, x) in sorted(par.items(), key=lambda kv: (kv[0][0], ZONES.index(kv[0][1]))):
        am, ax = (sum(alle[(arm, z)][i] for arm in pair) for i in (0, 1))
        if m + x < a.min_bp or am + ax < a.min_bp or ax == 0: dropped[z] += 1; continue
        kept[z] += 1; p, al = 100 * x / (m + x), 100 * ax / (am + ax); val[z][pair] = (p, al, p / al)
        f.write(f"{pair[0]}\t{pair[1]}\t{z}\t{m + x}\t{p:.4f}\t{am + ax}\t{al:.4f}\t{p / al:.4f}\n")
q = lambda v: (st.median(v), *[st.quantiles(v, n=4)[i] for i in (0, 2)]) if len(v) > 1 else (v[0], v[0], v[0])
with open(a.out + ".summary.tsv", "w") as f:
    f.write("zone_kb\tarm_pairs\tarm_pairs_dropped\t" + "\t".join(f"{k}_{s}" for k in ("paralogous_pct", "allelic_pct", "ratio") for s in ("median", "q1", "q3")) + "\tpairs_also_in_10_500\tparalogous_below_own_10_500\tallelic_below_own_10_500\tratio_below_own_10_500\n")
    for z in ZONES:
        if not val[z]: continue
        both = [(v, val["10-500"][p]) for p, v in val[z].items() if p in val["10-500"]]
        f.write(f"{z}\t{kept[z]}\t{dropped[z]}\t" + "\t".join(f"{y:.4f}" for i in range(3) for y in q([v[i] for v in val[z].values()])) + f"\t{len(both)}\t" + "\t".join(str(sum(v[i] < w[i] for v, w in both)) for i in range(3)) + "\n")
        log(f"zone {z}: {kept[z]} arm pairs kept, {dropped[z]} dropped (below {a.min_bp} aligned bases or no allelic mismatch)")
log("done")
