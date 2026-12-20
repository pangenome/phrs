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
their own 10-500 kb value), OUT.both.tsv (the pairs of arms measured within and beyond 10 kb, all and by their paralogous
divergence beyond 10 kb: medians, changes in percentage points, counts), OUT.arms.tsv (allelic divergence per arm in the two zones), OUT.fixed.tsv (median ratio per bin over the pairs of arms with a
ratio in every bin up to 50 kb, a set that does not change with distance). Log to stderr.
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
# pairs of arms measured in both zones, all and by their paralogous divergence beyond 10 kb
CL = (("all", 0, 1e9), ("below_1pct", 0, 1), ("1_to_2pct", 1, 2), ("2pct_or_more", 2, 1e9), ("3pct_or_more", 3, 1e9))
both = [(val["0-10"][p], val["10-500"][p]) for p in val["0-10"] if p in val["10-500"]]
with open(a.out + ".both.tsv", "w") as f:
    f.write("paralogous_divergence_beyond_10kb\tarm_pairs\tratio_median_within_10kb\tratio_median_beyond_10kb\tratio_lower_within\tparalogous_median_within\tparalogous_median_beyond\tparalogous_lower_within\tparalogous_change_median_points\tallelic_change_median_points\tparalogous_rises_less_than_allelic\n")
    for name, lo, hi in CL:
        v = [(t, r) for t, r in both if lo <= r[0] < hi]
        f.write(f"{name}\t{len(v)}\t{st.median(t[2] for t, r in v):.4f}\t{st.median(r[2] for t, r in v):.4f}\t{sum(t[2] < r[2] for t, r in v)}\t{st.median(t[0] for t, r in v):.4f}\t{st.median(r[0] for t, r in v):.4f}\t{sum(t[0] < r[0] for t, r in v)}\t{st.median(t[0] - r[0] for t, r in v):.4f}\t{st.median(t[1] - r[1] for t, r in v):.4f}\t{sum(t[0] - r[0] < t[1] - r[1] for t, r in v)}\n")
        log(f"both zones, class {name}: {len(v)} arm pairs")
# allelic divergence per arm, each arm once
with open(a.out + ".arms.tsv", "w") as f:
    f.write("arm\tallelic_bp_within_10kb\tallelic_pct_within_10kb\tallelic_bp_beyond_10kb\tallelic_pct_beyond_10kb\n"); na = 0
    for arm in sorted({k[0] for k in alle}):
        (tm, tx), (rm, rx) = alle[(arm, "0-10")], alle[(arm, "10-500")]
        if tm + tx < a.min_bp or rm + rx < a.min_bp: log(f"arm {arm} dropped: {tm + tx} and {rm + rx} allelic bases"); continue
        na += 1; f.write(f"{arm}\t{tm + tx}\t{100 * tx / (tm + tx):.4f}\t{rm + rx}\t{100 * rx / (rm + rx):.4f}\n")
log(f"arms with allelic bases in both zones: {na}")
# the profile over a fixed set: the pairs of arms with a ratio in every bin up to 50 kb
BINS = [z for z in ZONES if z in bins]; upto = [z for z in BINS if bins[z][1] <= 50]
fixed = [p for p in val[BINS[0]] if all(p in val[z] for z in upto)]
with open(a.out + ".fixed.tsv", "w") as f:
    f.write("zone_kb\tarm_pairs_of_the_fixed_set\tratio_median\n")
    for z in BINS:
        v = [val[z][p][2] for p in fixed if p in val[z]]
        if v: f.write(f"{z}\t{len(v)}\t{st.median(v):.4f}\n")
log(f"fixed set: {len(fixed)} pairs of arms with a ratio in every bin up to 50 kb ({len(upto)} bins)")
log("done")
