#!/usr/bin/env python3
"""Summary of the per-cluster read votes (cluster_vote.py) of one version.

usage: cluster_vote_summary.py OUT_TSV CLUSTERS_TSV...   (one <version>.<sample>.clusters.tsv per sample)
final: for homopolymer/STR-length-only clusters ONT is not used (ONT misreads run lengths): HiFi new -> correction, old ->
new_error, none -> undecided; other clusters keep the cluster_vote.py verdict. Prints counts by main/extra and final.
"""
import collections, sys
out, fs = sys.argv[1], sys.argv[2:]; rows = []
for f in fs:
    L = [l.rstrip("\n").split("\t") for l in open(f)]; rows += [dict(zip(L[0], r)) for r in L[1:]]
for r in rows:
    r["final"] = ({"new": "correction", "old": "new_error", "none": "undecided"}[r["hifi_call"]] if r["repeat_length_only"] != "no" else r["verdict"])
with open(out, "w") as o:
    h = list(rows[0].keys()); o.write("\t".join(h) + "\n")
    for r in rows: o.write("\t".join(r[k] for k in h) + "\n")
c = collections.Counter((r["main"], r["final"]) for r in rows)
for m in ("yes", "no"):
    print(f"{'main' if m == 'yes' else 'extra'} clusters: {sum(v for (a, _), v in c.items() if a == m)}; " + ", ".join(f"{f} {v}" for (a, f), v in sorted(c.items()) if a == m))
