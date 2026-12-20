#!/usr/bin/env python3
"""Sensitivity of the telomere profile per pair of arms (scripts/ci/telomere_profile_arm_pairs.py) to the analysis choices.
Same input and same computation (unordered pairs of arms on different chromosomes, allelic divergence summed over the two arms,
pairs measured in both zones), one row per choice: the cut between the terminal zone and the rest, the start of the terminal
zone, the offset between the two copies (records at the same distance, any record, records shifted by less than 50 bp), arms
left out, the minimum of aligned bases. The first row is the choice of the paper and must equal the row "all" of
telomere_profile_arm_pairs.both.tsv.
usage: telomere_profile_sensitivity.py TABLE.tsv.xz > OUT.tsv"""
import csv, lzma, re, statistics as st, sys, time
from collections import defaultdict
log = lambda s: print(f"[{time.strftime('%F %T %Z')}] {s}", file=sys.stderr, flush=True)
OFF = {"below_2kb": ("lt50", "50_499", "500_1999"), "any": ("lt50", "50_499", "500_1999", "ge2000"), "below_50bp": ("lt50",)}
ACRO = r"chr(13|14|15|21|22)_p"; XY = r"chr[XY]_[pq]"
CHOICES = [  # name, start of the terminal zone, cut, offset, arms left out (regex), minimum aligned bases
    ("paper", 0, 10, "below_2kb", None, 100000), ("cut_6kb", 0, 6, "below_2kb", None, 100000), ("cut_20kb", 0, 20, "below_2kb", None, 100000),
    ("cut_30kb", 0, 30, "below_2kb", None, 100000), ("terminal_zone_2_to_10kb", 2, 10, "below_2kb", None, 100000),
    ("terminal_zone_6_to_10kb", 6, 10, "below_2kb", None, 100000), ("any_offset", 0, 10, "any", None, 100000),
    ("offset_below_50bp", 0, 10, "below_50bp", None, 100000), ("without_acrocentric_short_arms", 0, 10, "below_2kb", ACRO, 100000),
    ("without_X_and_Y_arms", 0, 10, "below_2kb", XY, 100000), ("without_acrocentric_short_arms_X_and_Y", 0, 10, "below_2kb", ACRO + "|" + XY, 100000),
    ("min_10kb_aligned", 0, 10, "below_2kb", None, 10000), ("min_1Mb_aligned", 0, 10, "below_2kb", None, 1000000)]
rows = [r for r in csv.DictReader(lzma.open(sys.argv[1], "rt"), delimiter="\t") if r["arm"] != "ALL" and r["query_arm"] != "ALL" and r["sat_class"] == "any"]
log(f"input {sys.argv[1]}, {len(rows)} rows, {len(CHOICES)} choices")
print("choice\tterminal_zone_kb\trest_kb\toffset\tarms_left_out\tmin_aligned_bp\tarm_pairs\tratio_median_terminal\tratio_median_rest\tratio_lower_terminal\tparalogous_change_median_points\tallelic_change_median_points\tparalogous_rises_less_than_allelic")
for name, start, cut, off, out, minbp in CHOICES:
    par, alle = defaultdict(lambda: [0, 0]), defaultdict(lambda: [0, 0])
    for r in rows:
        lo, hi = map(int, r["bin_kb"].split("-"))
        if lo < start or (lo < cut < hi): continue  # before the terminal zone, or a bin that straddles the cut
        if out and (re.fullmatch(out, r["arm"]) or re.fullmatch(out, r["query_arm"])): continue
        z = hi <= cut; m, x = (sum(int(r[f"{k}_off_{o}"]) for o in OFF[off]) for k in ("match", "mismatch"))
        o = alle[(r["arm"], z)] if r["class"] == "allelic" else par[(tuple(sorted((r["arm"], r["query_arm"]))), z)]; o[0] += m; o[1] += x
    val = defaultdict(dict)
    for (pair, z), (m, x) in par.items():
        am, ax = (sum(alle[(arm, z)][i] for arm in pair) for i in (0, 1))
        if m + x >= minbp and am + ax >= minbp and ax > 0: val[z][pair] = (100 * x / (m + x), 100 * ax / (am + ax), (x / (m + x)) / (ax / (am + ax)))
    both = [(val[True][p], val[False][p]) for p in val[True] if p in val[False]]
    print(f"{name}\t{start}-{cut}\t{cut}-500\t{off}\t{out or 'none'}\t{minbp}\t{len(both)}\t{st.median(t[2] for t, r in both):.4f}\t{st.median(r[2] for t, r in both):.4f}\t{sum(t[2] < r[2] for t, r in both)}\t"
          f"{st.median(t[0] - r[0] for t, r in both):.4f}\t{st.median(t[1] - r[1] for t, r in both):.4f}\t{sum(t[0] - r[0] < t[1] - r[1] for t, r in both)}")
    log(f"{name}: {len(both)} arm pairs in both zones")
log("done")
