#!/usr/bin/env python3
"""Community-by-community matching of two sequence-level partitions (TSV with a header, item then community; items
in both are compared). For each community of A: the community of B with the largest overlap, the Jaccard of the two
member sets, and whether the match is mutual (each is the other's best). Prints the number of mutual matches with
Jaccard 1 (identical), >= 0.9, and the remaining communities with their sizes and best partners.
usage: community_matching.py A.tsv B.tsv"""
import collections, csv, sys

def load(f):
    r = list(csv.reader(open(f), delimiter="\t")); return {x[0]: x[1] for x in r[1:] if x}

a, b = load(sys.argv[1]), load(sys.argv[2]); common = set(a) & set(b)
ga, gb = collections.defaultdict(set), collections.defaultdict(set)
for x in common: ga[a[x]].add(x); gb[b[x]].add(x)
def best(g1, g2, lab2):
    out = {}
    for k, v in g1.items():
        m = collections.Counter(lab2[x] for x in v).most_common(1)[0][0]
        out[k] = (m, len(v & g2[m]) / len(v | g2[m]))
    return out
ba, bb = best(ga, gb, b), best(gb, ga, a)
mut = {k: v for k, v in ba.items() if bb[v[0]][0] == k}
same = sum(1 for k, v in mut.items() if v[1] == 1); hi = sum(1 for k, v in mut.items() if v[1] >= 0.9)
print(f"items A {len(a)}, B {len(b)}, common {len(common)}; communities A {len(ga)}, B {len(gb)}; mutual best matches {len(mut)}, identical {same}, Jaccard >= 0.9 {hi}")
for k, (m, j) in sorted(ba.items(), key=lambda t: t[1][1]):
    if j < 1: print(f"  A {k} ({len(ga[k])}) -> B {m} ({len(gb[m])}): Jaccard {j:.3f}{' mutual' if k in mut else ''}")
