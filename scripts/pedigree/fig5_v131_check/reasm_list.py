#!/usr/bin/env python3
"""Region list for the local reassembly (reasm_worker.sh / reasm_local.sh) from reasm_candidates.py output (v1.3.2 coordinates of
v132_work/full): regions outside the IG/TR/HLA masks (illumina/immune/*.mask.bed) with MIN <= error_kmers < MAX, minus the regions
already in the EXCLUDE lists, converted to v1.3.1 coordinates with v132_work/full/HAP.chain (target v1.3.1, query v1.3.2).
usage (in washu_v131): reasm_list.py CANDIDATES_TSV MIN MAX [EXCLUDE_LIST ...] > LIST   rows: HAP CHR START END START132 END132
"""
import sys, glob, collections
M = collections.defaultdict(list)
for f in glob.glob("illumina/immune/*.mask.bed"):
    for l in open(f): c, s, e = l.split()[:3]; M[c].append((int(s), int(e)))
lo, hi = int(sys.argv[2]), float(sys.argv[3]); done = {tuple(l.split()[:2] + l.split()[4:6]) for f in sys.argv[4:] for l in open(f)}
n = {"mask": 0, "range": 0, "done": 0, "out": 0}
for l in list(open(sys.argv[1]))[1:]:
    r = l.split("\t"); c, s, e, k = r[1], int(r[2]), int(r[3]), int(r[5])
    if not lo <= k < hi: n["range"] += 1; continue
    if any(a < e and s <= b for a, b in M[c]): n["mask"] += 1; continue
    if (r[0], c.split("#")[2], str(s), str(e)) in done: n["done"] += 1; continue
    blk = []  # (q_start, q_end, t_start) ungapped blocks of the contig chain, 0-based
    with open(f"v132_work/full/{r[0]}.chain") as ch:
        on = False
        for x in ch:
            x = x.split()
            if not x: continue
            if x[0] == "chain": on = x[2] == c; t, q = int(x[5]), int(x[10]); continue
            if on:
                m = int(x[0]); blk.append((q, q + m, t))
                if len(x) == 3: t += m + int(x[1]); q += m + int(x[2])
    if not blk: sys.exit(f"ERROR no chain for {c}")
    def lift(p):  # 1-based v1.3.2 -> 1-based v1.3.1 (gap: nearest block edge)
        for a, b, t in blk:
            if a < p <= b: return t + p - a
            if p <= a: return t + 1
        a, b, t = blk[-1]; return t + b - a
    print(r[0], c.split("#")[2], lift(s), lift(e), s, e); n["out"] += 1
print(f"reasm_list: {n['out']} regions listed; skipped {n['range']} outside {lo} <= error_kmers < {hi}, {n['mask']} in IG/TR/HLA masks, {n['done']} already in {sys.argv[4:]}", file=sys.stderr)
