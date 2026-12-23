#!/usr/bin/env python3
"""Paralogous/allelic divergence ratio per chromosome arm (arms without a community are written as none), within and beyond 10 kb of the telomere (Extended Data Fig. 6).

Input: the per-base table of divergence_by_distance_per_base.py with rows per query arm (class, arm, query_arm, bin_kb,
sat_class, match_off_*, mismatch_off_*), records whose query and target lie within 2 kb of the same distance.
Per arm and zone (0-10 kb, 10-500 kb): paralogous divergence = mismatches / aligned bases over every record between the
arm and an arm of another chromosome (both directions), allelic divergence = the same over the records between two
flanks of the arm, ratio = paralogous / allelic. An arm has a value in a zone with at least --min-bp aligned bases in
both classes. Tip-gene arms (terra_tip_summary.tsv, row tss_within_2kb_ends, field tip_arms) against the other arms:
two-sided Mann-Whitney U test per zone, chrY arms left out because CHM13 has no Y.
Outputs: OUT.tsv (one row per arm), OUT.community.tsv (median per community and zone), OUT.tipgene.tsv. Log to stderr.
usage: telomere_profile_arms.py TABLE.tsv.xz ASSIGNMENTS.tsv TIP_SUMMARY.tsv OUT [--min-bp 100000] [--offsets lt50,50_499,500_1999]"""
import argparse, csv, lzma, statistics as st, sys, time
from collections import defaultdict
import numpy as np
from scipy.stats import mannwhitneyu
ap = argparse.ArgumentParser(); [ap.add_argument(x) for x in ("table", "assignments", "tip", "out")]; ap.add_argument("--min-bp", type=int, default=100000); ap.add_argument("--offsets", default="lt50,50_499,500_1999", help="offset classes counted (lt50, 50_499, 500_1999, ge2000)"); a = ap.parse_args()
log = lambda s: print(f"[{time.strftime('%F %T %Z')}] {s}", file=sys.stderr, flush=True)
log(f"input {a.table}, assignments {a.assignments}, tip summary {a.tip}, out {a.out}, min aligned bases per arm, class and zone {a.min_bp}, offset classes {a.offsets}")
CUT = 10; BOOT = 100000; ZONES = (f"0-{CUT}", f"{CUT}-500")
M = [f"match_off_{o}" for o in a.offsets.split(",")]; X = [f"mismatch_off_{o}" for o in a.offsets.split(",")]
cnt, n = defaultdict(lambda: [0, 0]), 0
for r in csv.DictReader(lzma.open(a.table, "rt"), delimiter="\t"):
    if r["arm"] == "ALL" or r["query_arm"] == "ALL" or r["sat_class"] != "any": continue
    n += 1; z = ZONES[0] if int(r["bin_kb"].split("-")[1]) <= CUT else ZONES[1]
    m, x = sum(int(r[k]) for k in M), sum(int(r[k]) for k in X)
    for arm in ({r["arm"]} if r["class"] == "allelic" else {r["arm"], r["query_arm"]}):
        o = cnt[(arm, "allelic" if r["class"] == "allelic" else "paralogous", z)]; o[0] += m; o[1] += x
comm = defaultdict(lambda: "none", {r["ChromArm"]: r["Community"] for r in csv.DictReader(open(a.assignments), delimiter="\t")})
arms = sorted({k[0] for k in cnt}); log(f"rows used {n}, arms {len(arms)}, arms with a community {sum(x in comm for x in arms)}")
val = defaultdict(dict)
with open(a.out + ".tsv", "w") as f:
    f.write("arm\tcommunity\t" + "\t".join(f"{c}_{k}_{z}kb" for z in ZONES for c in ("paralogous", "allelic") for k in ("bp", "pct")) + "\t" + "\t".join(f"ratio_{z}kb" for z in ZONES) + "\n")
    for arm in arms:
        row = []
        for z in ZONES:
            (pm, px), (am, ax) = cnt[(arm, "paralogous", z)], cnt[(arm, "allelic", z)]
            ok = pm + px >= a.min_bp and am + ax >= a.min_bp and ax > 0
            if ok: val[z][arm] = (100 * px / (pm + px)) / (100 * ax / (am + ax))
            else: log(f"arm {arm} zone {z}: no ratio ({pm + px} paralogous and {am + ax} allelic bases, {ax} allelic mismatches)")
            row += [str(pm + px), f"{100 * px / (pm + px):.4f}" if pm + px else "NA", str(am + ax), f"{100 * ax / (am + ax):.4f}" if am + ax else "NA"]
        f.write(f"{arm}\t{comm[arm]}\t" + "\t".join(row) + "\t" + "\t".join(f"{val[z][arm]:.4f}" if arm in val[z] else "NA" for z in ZONES) + "\n")
both = [x for x in val[ZONES[0]] if x in val[ZONES[1]]]
log(f"arms with a ratio: {len(val[ZONES[0]])} within {CUT} kb, {len(val[ZONES[1]])} beyond, {len(both)} in both; lower within in {sum(val[ZONES[0]][x] < val[ZONES[1]][x] for x in both)}")
with open(a.out + ".community.tsv", "w") as f:
    f.write("community\tzone_kb\tarms\tratio_median\tratio_min\tratio_max\n")
    for c in sorted(set(comm.values()) - {"none"}, key=lambda c: int(c[1:])) + ["none", "all"]:
        for z in ZONES:
            v = [val[z][x] for x in val[z] if c in ("all", comm[x])]
            if v: f.write(f"{c}\t{z}\t{len(v)}\t{st.median(v):.4f}\t{min(v):.4f}\t{max(v):.4f}\n")
    f.write(f"all\tboth\t{len(both)}\tlower_within\t{sum(val[ZONES[0]][x] < val[ZONES[1]][x] for x in both)}\tNA\n")
tip = next(l for l in open(a.tip) if l.startswith("tss_within_2kb_ends")).rstrip("\n").split("\t"); tip = set(tip[tip.index("tip_arms") + 1].split(","))
log(f"tip-gene arms: {len(tip)}")
with open(a.out + ".tipgene.tsv", "w") as f:
    f.write("zone_kb\ttip_arms\tmedian_tip\tother_arms\tmedian_other\tmann_whitney_p\tratio_of_medians\tratio_ci95_low\tratio_ci95_high\n"); rng = np.random.default_rng(1)
    for z in ZONES:
        x = [v for k, v in val[z].items() if k in tip and not k.startswith("chrY")]; y = [v for k, v in val[z].items() if k not in tip and not k.startswith("chrY")]
        p = mannwhitneyu(x, y, alternative="two-sided").pvalue
        b = np.percentile(np.median(rng.choice(x, (BOOT, len(x))), axis=1) / np.median(rng.choice(y, (BOOT, len(y))), axis=1), (2.5, 97.5))  # arms resampled within each group
        f.write(f"{z}\t{len(x)}\t{st.median(x):.4f}\t{len(y)}\t{st.median(y):.4f}\t{p:.4f}\t{st.median(x) / st.median(y):.4f}\t{b[0]:.4f}\t{b[1]:.4f}\n"); log(f"tip-gene test zone {z}: {len(x)} tip arms median {st.median(x):.2f}, {len(y)} other arms median {st.median(y):.2f}, p {p:.3f}")
log("done")
