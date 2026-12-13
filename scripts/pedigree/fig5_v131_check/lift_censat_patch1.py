#!/usr/bin/env python3
"""Lift the release cenSat annotation of one WashU sample from v1.3.1 (annot_v131b, contigs SAMPLE.chrN.haplotypeH, or maternal/paternal for PAN027 = #1/#2) to
v1.3.1-patch1 through the release chain files (SAMPLE.hapH.v1.3.1_to_patch1.chain, one chain per contig, names SAMPLE#H#chrN).
Each BED start and end is projected through the ungapped blocks of the contig's chain; a coordinate inside a gap of the target
(sequence removed or replaced in patch1) moves to the nearest block edge, and every such row is logged. Writes
OUT_DIR/SAMPLE.polished.diploid.cenSat.bed (same columns and contig names, thickStart/thickEnd set to the new start/end) and
OUT_DIR/SAMPLE.polished.cenSat.active_hor.bed (rows whose name starts with active_hor), and logs per contig the shift of the
first start and the last end of the active-HOR rows.
usage: lift_censat_patch1.py SAMPLE BED_V131B CHAIN_DIR OUT_DIR [CHAIN_TAG]
  CHAIN_TAG: chain file middle part, v1.3.1_to_patch1 (patch1) or v1.3.1_to_v1.3.2 (release v1.3.2)"""
import bisect, collections, os, sys
sm, bed, cd, out = sys.argv[1:5]; tag = sys.argv[5] if len(sys.argv) > 5 else "v1.3.1_to_patch1"
print(f"{sm}: bed {bed}, chains {cd}/{sm}.hapH.{tag}.chain, out {out}", file=sys.stderr)
blocks = {}
for h in (1, 2):
    f = f"{cd}/{sm}.hap{h}.{tag}.chain"; cur = None
    for l in open(f):
        x = l.split()
        if not x: continue
        if x[0] == "chain":
            if x[4] != "+" or x[9] != "+": sys.exit(f"FATAL {f}: minus strand chain {l.strip()}")
            cur = x[2]; ts, qs = int(x[5]), int(x[10]); blocks[cur] = []
            continue
        size = int(x[0]); blocks[cur].append((ts, qs, size)); ts += size; qs += size
        if len(x) == 3: ts += int(x[1]); qs += int(x[2])
print(f"{sm}: chains for {len(blocks)} contigs", file=sys.stderr)
def lift(c, p):
    b = blocks[c]; i = bisect.bisect_right([t for t, _, _ in b], p) - 1
    if i < 0: return b[0][1], True
    t, q, s = b[i]
    if p <= t + s: return q + (p - t), False
    return (q + s, True) if i + 1 == len(b) or p - (t + s) <= b[i + 1][0] - p else (b[i + 1][1], True)
HN = {"haplotype1": "1", "maternal": "1", "haplotype2": "2", "paternal": "2"}  # README: PAN027 haplotype 1 maternal, 2 paternal
os.makedirs(out, exist_ok=True); rows = []; moved = 0; ahor = collections.defaultdict(list); n = 0
for l in open(bed):
    f = l.rstrip("\n").split("\t"); smp, chrom, hap = f[0].split(".")
    if smp != sm: sys.exit(f"FATAL row of {smp} in {bed}")
    c = f"{sm}#{HN[hap]}#{chrom}"
    if c not in blocks: sys.exit(f"FATAL {c} has no chain")
    s0, e0 = int(f[1]), int(f[2]); (s, ms), (e, me) = lift(c, s0), lift(c, e0)
    if ms or me: moved += 1; print(f"  in a gap: {f[0]}:{s0}-{e0} {f[3]} -> {s}-{e}", file=sys.stderr)
    if e <= s: sys.exit(f"FATAL {f[0]}:{s0}-{e0} lifts to an empty interval")
    f[1], f[2] = str(s), str(e)
    if len(f) > 7: f[6], f[7] = str(s), str(e)
    rows.append(f); n += 1
    if f[3].startswith("active_hor"): ahor[f[0]].append((s0, e0, s, e))
with open(f"{out}/{sm}.polished.diploid.cenSat.bed", "w") as o: o.write("".join("\t".join(f) + "\n" for f in rows))
with open(f"{out}/{sm}.polished.cenSat.active_hor.bed", "w") as o: o.write("".join("\t".join(f) + "\n" for f in rows if f[3].startswith("active_hor")))
for k, v in sorted(ahor.items()):
    print(f"  {k}: active HOR {len(v)} rows, first start {min(x[0] for x in v)} -> {min(x[2] for x in v)}, last end {max(x[1] for x in v)} -> {max(x[3] for x in v)}", file=sys.stderr)
print(f"{sm}: lifted {n} rows ({sum(len(v) for v in ahor.values())} active HOR), {moved} with an end in a chain gap", file=sys.stderr)
