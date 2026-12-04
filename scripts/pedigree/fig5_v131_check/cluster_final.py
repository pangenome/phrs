#!/usr/bin/env python3
"""Final call per cluster of differences: read vote (cluster_vote_summary.py) + inheritance (inherit_check.py).

usage: cluster_final.py VOTE_SUMMARY_TSV INHERIT_TSV OUT_TSV
inheritance = what the relatives with the same inherited copy (ibd = yes) carry in their released assembly: new, old, mixed
(relatives disagree) or none (no relative with the same copy).
final: inheritance old -> new_error (conflict when the reads say correction); inheritance new -> correction (conflict when
the reads say new_error); no inheritance -> reads: correction / weak_new -> correction_reads, new_error / weak_old ->
new_error_reads, else undecided. Prints counts for main and extra clusters, and the list of extra clusters.
"""
import collections, sys
V, I, OUT = sys.argv[1:4]
def tsv(f):
    L = [l.rstrip("\n").split("\t") for l in open(f)]; return [dict(zip(L[0], r)) for r in L[1:]]
inh = collections.defaultdict(list)
for r in tsv(I):
    if r["ibd"] == "yes": inh[r["key"]].append((r["relative"], r["rel_has"], r["hifi_old"], r["hifi_new"]))
rows = tsv(V)
for r in rows:
    h = inh.get(r["key"], []); s = {x[1] for x in h if x[1] != "neither"}
    r["inherit"] = "none" if not s else s.pop() if len(s) == 1 else "mixed"
    r["inherit_detail"] = ";".join(f"{a}:{b}(HiFi {c}/{d})" for a, b, c, d in h) or "-"
    rv, ih = r["final"], r["inherit"]
    if ih == "old": r["call"] = "conflict" if rv == "correction" else "new_error"
    elif ih == "new": r["call"] = "conflict" if rv == "new_error" else "correction"
    else: r["call"] = {"correction": "correction_reads", "weak_new": "correction_reads", "new_error": "new_error_reads", "weak_old": "new_error_reads"}.get(rv, "undecided")
with open(OUT, "w") as o:
    k = list(rows[0].keys()); o.write("\t".join(k) + "\n")
    for r in rows: o.write("\t".join(r[x] for x in k) + "\n")
for m in ("yes", "no"):
    c = collections.Counter(r["call"] for r in rows if r["main"] == m)
    print(f"{'main' if m == 'yes' else 'extra'} clusters {sum(c.values())}: " + ", ".join(f"{a} {b}" for a, b in sorted(c.items())))
print("extra clusters: key | differences | repeat | reads HiFi old/new, ONT old/new -> reads | inheritance -> call")
for r in sorted((r for r in rows if r["main"] == "no"), key=lambda r: (r["call"], r["key"])):
    print(f"  {r['key']} | {r['differences']} | {r['repeat_length_only']} | {r['hifi_old']}/{r['hifi_new']}, {r['ont_old']}/{r['ont_new']} -> {r['final']} | {r['inherit']} {r['inherit_detail']} -> {r['call']}")
