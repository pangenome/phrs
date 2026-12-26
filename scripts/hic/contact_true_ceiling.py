#!/usr/bin/env python3
"""Largest share of the contacts between PHRs of two arms that can be true, from the distances of contact_replaced_distance.py. A false contact has two pieces of one chromosome, close to each other on the end that explains both, a true one has
two independent places. We count as true every contact with its pieces more than D apart, and add the true contacts that lie closer: share beyond D / share beyond D for pieces of different reads, divided by the same ratio in a map made
only of true contacts (which is below 1, because a mate can read through the ligation into the other side). The contacts that no single end explains all count as true.
usage: contact_true_ceiling.py DIR OUT_TSV MAP=CHECK_TSV [..]   (DIR holds MAP.npz and MAP_true.npz, CHECK_TSV is the table of contact_genome_check.py)"""
import collections, csv, re, sys, numpy as np
d, out = sys.argv[1:3]; arm = lambda e: re.sub("_MATERNAL|_PATERNAL", "", e); TH = [5000, 10000, 20000, 50000, 100000]
def part(name, by):  # per arm: weight beyond D observed, the same for pieces of different reads
    z = np.load(f"{d}/{name}.npz"); w = z["weight"] if by == "read" else np.ones(len(z["weight"])); A = np.array([arm(e) for e in z["end"]]); U, i = np.unique(A, return_inverse=True); s = z["shuffled"]; k = s >= 0; n = np.maximum(k.sum(1), 1)
    return np.array([[np.bincount(i, w * (z["distance"] > t)), np.bincount(i, w * ((s > t) & k).sum(1) / n)] for t in TH])
def ratio(P):  # value and standard error (jackknife over the arms)
    o, s = P[:, 0], P[:, 1]; v = (o.sum(1)[:, None] - o) / (s.sum(1)[:, None] - s); n = o.shape[1]; return o.sum(1) / s.sum(1), np.sqrt((n - 1) / n * ((v - v.mean(1)[:, None]) ** 2).sum(1))
with open(out, "w") as f:
    print("map", "weight", "beyond_kb", "contacts", "explained", "left_out_edits", "observed_over_different", "same_in_true_map", "ceiling", "low", "high", sep="\t", file=f)
    for a in sys.argv[3:]:
        name, ck = a.split("="); n = collections.Counter()
        for c in csv.DictReader(open(ck), delimiter="\t"):
            if arm(c["end_a"]) == arm(c["end_b"]): continue
            n["left" if max(int(c["edits_a"]), int(c["edits_b"])) > 60 else "explained" if int(c["extra_edits"]) <= 2 and re.search("_[pq]$", c["one_end"]) else "other"] += 1
        for by in ("read", "contact"):
            (r, s), (t, u) = ratio(part(name, by)), ratio(part(name + "_true", by)); q = r / t; se = q * np.hypot(s / r, u / t); g = lambda x: 100 * (x * n["explained"] + n["other"]) / (n["explained"] + n["other"])
            for i, D in enumerate(TH): print(name, by, D // 1000, n["explained"] + n["other"], n["explained"], n["left"], f"{r[i]:.5f}", f"{t[i]:.5f}", *(f"{g(x):.5f}" for x in (q[i], q[i] - 1.96 * se[i], q[i] + 1.96 * se[i])), sep="\t", file=f)
