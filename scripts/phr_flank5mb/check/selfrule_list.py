#!/usr/bin/env python3
"""List every flank whose PHR length changes between the coded rule and the written (own chromosome) rule, with both lengths.
usage: selfrule_list.py PER_WINDOW.tsv"""
import sys, csv, collections, re
win = collections.defaultdict(list)
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    win[r["seq"]].append((int(r["dist_from_telomere"]), int(r["n_chrs"]), set(r["chrs_involved"].split(",")) if r["chrs_involved"] != "." else set()))
def walk(ws, own, strict):
    end = fails = 0
    for d, n, chrs in sorted(ws):
        if n >= 2 and (own in chrs if strict else True): end, fails = d + 5000, 0
        else:
            fails += 1
            if fails >= 4: break
    return end
ch = []
for s, ws in win.items():
    own = re.search(r"_(chr[0-9XY]+)_[pq]arm$", s).group(1)
    a, b = walk(ws, own, False), walk(ws, own, True)
    if a != b: ch.append((s, a, b))
print(f"changed {len(ch)}")
for s, a, b in sorted(ch, key=lambda x: -x[1]): print(f"{s}\t{a}\t{b}")
