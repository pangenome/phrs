#!/usr/bin/env python3
"""Telomere-anchored duplication: windows 0..K-1 (next to the telomere) all have a same-flank partner >= MINOFF windows farther from the telomere, all partners on one diagonal (offsets within SPREAD).
That is a second copy of the end deeper in the flank, the signature of a wrong join that appends another copy of the same end.
usage: kmer_tel_dup.py ALL_SELF.tsv.gz WINDOW_BP OUT_TSV [K=3 MINOFF=5 SPREAD=2]
out: flank, flagged (0/1), offset_kb (median partner offset x window), windows_on_diagonal (all windows i with partner offset within SPREAD of that median), windows."""
import sys, gzip, re, csv, collections, statistics as st
IN, W, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]; K, MO, SP = (int(x) for x in (sys.argv[4:7] if len(sys.argv) > 6 else (3, 5, 2)))
P = re.compile(r"^(.+)\|(\d+)\|\d+$"); D = collections.defaultdict(dict); n = collections.Counter()
for r in csv.DictReader(gzip.open(IN, "rt"), delimiter="\t"):
    f, i = P.match(r["window"]).groups(); i = int(i); n[f] += 1
    if r["dup_best"] != "NA": D[f][i] = int(r["dup_idx"]) - i
with open(OUT, "w") as o:
    o.write("flank\tflagged\toffset_kb\twindows_on_diagonal\twindows\n"); nf = 0
    for f in sorted(n):
        d = D.get(f, {}); offs = [d.get(i) for i in range(K)]; flag = 0; mo = ""; on = 0
        if all(x is not None and x >= MO for x in offs) and max(offs) - min(offs) <= SP:
            flag = 1; mo = st.median(offs); on = sum(1 for x in d.values() if abs(x - mo) <= SP); nf += 1
        o.write(f"{f}\t{flag}\t{'' if mo == '' else mo * W / 1000:.0f}\t{on}\t{n[f]}\n" if mo != "" else f"{f}\t0\t\t0\t{n[f]}\n")
print(f"{len(n)} flanks, {nf} flagged (K {K}, min offset {MO} windows, spread {SP})", file=sys.stderr)
