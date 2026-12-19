#!/usr/bin/env python3
"""Per arm and k-mer set: flanks scanned, flanks carrying all k-mers of the set, at least half, at least one (proof_kmer_carriers.py --out-flank table).
The flank the set was made from is counted in column self and left out of the other columns.
usage: proof_tubb8_carriers_summary.py CARRIERS.flank.tsv SELF_FLANK_A SELF_FLANK_B OUT.tsv   (SELF_FLANK_A: flank of sets A, B; SELF_FLANK_B: flank of sets spec, L, R)"""
import collections, csv, sys
f, sa, sb, out = sys.argv[1:5]; own = {"A": sa, "B": sa, "spec": sb, "L": sb, "R": sb}
c = collections.defaultdict(collections.Counter)
for r in csv.DictReader(open(f), delimiter="\t"):
    k, a, n, N = r["set"], r["arm"], int(r["kmers_present"]), int(r["kmers_in_set"]); x = c[(k, a)]
    if r["flank"] == own[k]: x["self"] += 1; continue
    x["flanks_scanned"] += 1; x["all"] += n == N; x["at_least_half"] += 2 * n >= N; x["at_least_one"] += n > 0
with open(out, "w") as fh:
    fh.write("set\tarm\tflanks_scanned\tcarrying_all_kmers\tcarrying_at_least_half\tcarrying_at_least_one\tsource_flank_in_arm\n")
    for (k, a), x in sorted(c.items(), key=lambda kv: (kv[0][0], -kv[1]["at_least_half"], kv[0][1])):
        if x["at_least_one"] or x["self"]: fh.write(f"{k}\t{a.replace('chr', '').replace('_', '')}\t{x['flanks_scanned']}\t{x['all']}\t{x['at_least_half']}\t{x['at_least_one']}\t{x['self']}\n")
