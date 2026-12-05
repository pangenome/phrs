#!/usr/bin/env python3
"""R1-M8: recovered fraction of known shared systems by the CHM13 PHRs of a PHR call. Truth in CHM13v2.0 coordinates:
PAR2 from the T2T PAR BED (chm13v2.0_PAR.bed: chrX 153925834-154259566, 0-based half-open), and for an end pair A/B (4q/10q,
10p/18p) the union of CHM13 segmental duplications (chm13v2.0_SD.full.bed, Vollger et al.) on A's telomere-anchored flank whose
partner interval overlaps B's flank, at any identity and at fracMatch >= 0.95. Recovered fraction = bp of the truth inside the
CHM13 PHR of A / bp of the truth inside A's flank (the flank is the telomere-trimmed 500 kb that the PHR call sees).
usage: known_system_recovery.py CALLS_TSV SD_FULL_BED PAR_BED"""
import csv, re, sys
calls, sdf, parf = sys.argv[1:4]
fl = {}
for r in csv.DictReader(open(calls), delimiter="\t"):
    if not r["seq"].startswith("CHM13#"): continue
    m = re.match(r"CHM13#0#(chr\w+):(\d+)-(\d+)_chr\w+_([pq])arm$", r["seq"]); c, s, e, a = m.group(1), int(m.group(2)) - 1, int(m.group(3)), m.group(4)
    phr = None if r["region_start"] == "." else (s + int(r["region_start"]), s + int(r["region_end"]))
    fl[c + a] = (c, s, e, phr)
def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
ov = lambda iv, s, e: sum(max(0, min(e, y) - max(s, x)) for x, y in iv)
def report(name, end, truth):
    c, s, e, phr = fl[end]; t = merge([(max(x, s), min(y, e)) for x, y in truth if min(y, e) > max(x, s)])
    tot = ov(t, s, e); got = ov(t, *phr) if phr else 0
    print(f"{name}\tflank {c}:{s}-{e}\tPHR {phr[0] if phr else '-'}-{phr[1] if phr else '-'} ({(phr[1] - phr[0]) if phr else 0} bp)\ttruth in flank {tot} bp in {len(t)} intervals "
          f"({t[0][0] if t else '-'}-{t[-1][1] if t else '-'})\trecovered {got} bp = {100 * got / tot:.1f}%" if tot else f"{name}\tno truth in flank")
par = [l.split()[:3] for l in open(parf)]
report("PAR2 on Xq (T2T PAR BED)", "chrXq", [(int(s), int(e)) for c, s, e in par if c == "chrX" and int(s) > 0])
report("PAR1 on Xp (T2T PAR BED)", "chrXp", [(int(s), int(e)) for c, s, e in par if c == "chrX" and int(s) == 0])
sd = []
for l in open(sdf):
    if l.startswith("#"): continue
    f = l.rstrip("\n").split("\t"); sd.append((f[0], int(f[1]), int(f[2]), f[9], int(f[10]), int(f[11]), float(f[23])))
for a, b in (("chr4q", "chr10q"), ("chr10q", "chr4q"), ("chr10p", "chr18p"), ("chr18p", "chr10p")):
    ca, sa, ea, _ = fl[a]; cb, sb, eb, _ = fl[b]
    for lab, mi in (("any identity", 0), ("identity >= 0.95", 0.95)):
        report(f"{a} SDs with {b} ({lab})", a, [(x, y) for c1, x, y, c2, x2, y2, fm in sd if c1 == ca and c2 == cb and x2 < eb and y2 > sb and fm >= mi])
