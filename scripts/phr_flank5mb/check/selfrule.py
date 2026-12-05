#!/usr/bin/env python3
"""Replay the PHR walk from the paper's per-window table with two pass rules: as coded (>= 2 chromosomes with >= 5
alignments) and as written (the same, one of them the flank's own chromosome). Stop after 4 consecutive failures, failed
windows followed by a pass join the region (as find-multichr-regions-incremental.py). Prints the replay check against the
published calls and the differences. usage: selfrule.py PER_WINDOW.tsv CALLS.tsv"""
import sys, csv, collections, re
PW, CA = sys.argv[1:3]
win = collections.defaultdict(list)
for r in csv.DictReader(open(PW), delimiter="\t"):
    win[r["seq"]].append((int(r["dist_from_telomere"]), int(r["n_chrs"]), set(r["chrs_involved"].split(",")) if r["chrs_involved"] != "." else set(), r["passes_threshold"]))
pub = {}
for r in csv.DictReader(open(CA), delimiter="\t"):
    pub[r["seq"]] = 0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])
def walk(ws, own, strict):
    end, fails = 0, 0
    for d, n, chrs, _ in sorted(ws):
        ok = n >= 2 and (own in chrs if strict else True)
        if ok: end, fails = d + 5000, 0
        else:
            fails += 1
            if fails >= 4: break
    return end
bad_rule = sum(1 for ws in win.values() for d, n, c, p in ws if (n >= 2) != (p == "True"))
print(f"windows {sum(len(v) for v in win.values())}, flanks {len(win)}; coded rule vs passes_threshold column mismatches: {bad_rule}")
nself = sum(1 for s, ws in win.items() for d, n, c, p in ws if n >= 2 and re.search(r"_(chr[0-9XY]+)_[pq]arm$", s).group(1) not in c)
print(f"passing windows without the own chromosome among those with >= 5 alignments: {nself}")
same = diff = 0; ch = []
for s, ws in win.items():
    own = re.search(r"_(chr[0-9XY]+)_[pq]arm$", s).group(1)
    a, b = walk(ws, own, False), walk(ws, own, True)
    if s in pub and a != pub[s]: diff += 1
    else: same += 1
    if a != b: ch.append((s, own, a, b))
print(f"replay of the coded rule vs published PHR length: same {same}, different {diff}")
print(f"flanks whose PHR changes with the written rule: {len(ch)}; PHRs lost: {sum(1 for x in ch if x[3] == 0)}")
for s, own, a, b in ch[:15]: print(f"  {s}\t{a}\t->\t{b}")
print("by arm:", collections.Counter(re.search(r"_(chr[0-9XY]+_[pq])arm$", s).group(1) for s, *_ in ch).most_common())
arms = lambda strict: collections.Counter(re.search(r"_(chr[0-9XY]+_[pq])arm$", s).group(1) for s, ws in win.items()
                                          if walk(ws, re.search(r"_(chr[0-9XY]+)_[pq]arm$", s).group(1), strict) > 0)
a0, a1 = arms(False), arms(True)
print(f"PHRs coded {sum(a0.values())}, written {sum(a1.values())}; arms with a PHR coded {len(a0)}, written {len(a1)}; arms with >= 5 PHRs coded {sum(v >= 5 for v in a0.values())}, written {sum(v >= 5 for v in a1.values())}")
print("PHRs lost by arm:", {k: a0[k] - a1.get(k, 0) for k in a0 if a0[k] != a1.get(k, 0)})
