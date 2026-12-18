#!/usr/bin/env python3
"""Centromere mask of the pedigree scan in each query assembly's own coordinates (replaces the CHM13-coordinate mask).

The scan's depth filter (filter_query_windows_by_paf_depth.py, unchanged) drops every 2 kb query window that overlaps a BED row
labelled "Centromere" on the window's chromosome name. The original BED (chm13-annotations.bed) holds CHM13 intervals, applied
by name to every assembly. Its source is not recorded; on CHM13 it covers the active HOR array (23 of 23 chromosomes) plus the
flanking centromeric satellites. Rule (fitted on CHM13 only, reported in the CHM13 table): centromere = the block of cenSat rows
that are not ct (centromeric transition) or rDNA, merged across gaps shorter than GAP bp, that overlaps the span from the first
to the last active-HOR base of the contig. The same rule is applied to each query contig with the release cenSat annotation
(lifted to v1.3.2). One query contig per chromosome, so a BED keyed by chromosome name is exact for that query.

usage: cen_mask.py CHM13_MASK CHM13_CENSAT CHM13_CYTOBAND NAMES_TSV OUT_DIR SPEC...
SPEC = TAG:QUERY_FAI:CENSAT_BED:SAMPLE  (CENSAT_BED = SAMPLE.polished.diploid.cenSat.bed; source haplotype of each query contig
       from NAMES_TSV (query -> source) when listed there, else the query name itself)
Out: OUT_DIR/TAG.own_cen.bed (chrom start end Centromere, 0-based), OUT_DIR/cen_windows.tsv (per query and chromosome: windows
     dropped by the CHM13 mask and by the own mask), OUT_DIR/chm13_rule_fit.tsv, stdout log.
"""
import re, sys
from datetime import datetime
GAP = 10_000; W = 2000
HN = {"haplotype1": "1", "maternal": "1", "haplotype2": "2", "paternal": "2"}  # release README: PAN027 hap1 maternal, hap2 paternal
def log(*a): print(f"[{datetime.now().astimezone().isoformat(timespec='seconds')}]", *a, flush=True)
def typ(label): return re.split(r"[_(,]", label)[0].lower()
def block(rows, a0, a1):
    """rows (start, end, label); span of the merged non-ct/non-rDNA blocks that overlap [a0, a1)"""
    iv = sorted((s, e) for s, e, l in rows if typ(l) not in ("ct", "rdna"))
    bl = []
    for s, e in iv:
        if bl and s - bl[-1][1] < GAP: bl[-1][1] = max(bl[-1][1], e)
        else: bl.append([s, e])
    hit = [b for b in bl if b[0] < a1 and b[1] > a0]
    if not hit: sys.exit(f"ERROR no satellite block over the active HOR {a0}-{a1}")
    return min(b[0] for b in hit), max(b[1] for b in hit)
def windows(length, ivs):  # 2 kb tiles of the contig overlapping any interval, as the depth filter tests them
    out = set()
    for s, e in ivs:
        for i in range(s // W, min((e - 1) // W, (length - 1) // W) + 1):
            ws, we = i * W, min(i * W + W, length)
            if ws < e and we > s: out.add(i)
    return out

M_BED, CS_BED, CYTO, NAMES, OUT = sys.argv[1:6]; SPECS = sys.argv[6:]
log("start", " ".join(sys.argv[1:]), f"GAP {GAP} window {W}")
MASK = {}
for l in open(M_BED):
    x = l.rstrip("\n").split("\t")
    if len(x) > 3 and "centromere" in "\t".join(x[3:]).lower(): MASK.setdefault(x[0], []).append((int(x[1]), int(x[2])))
log(f"CHM13 mask: {sum(len(v) for v in MASK.values())} rows on {len(MASK)} chromosomes, {sum(e - s for v in MASK.values() for s, e in v)} bp")
# rule fit on CHM13: active HOR = union of the acen cytobands (CHM13 acen = active HOR array)
ACEN = {}
for l in open(CYTO):
    x = l.split()
    if x[4] == "acen": a = ACEN.get(x[0], (1 << 40, 0)); ACEN[x[0]] = (min(a[0], int(x[1])), max(a[1], int(x[2])))
CS = {}
for l in open(CS_BED):
    x = l.rstrip("\n").split("\t"); CS.setdefault(x[0], []).append((int(x[1]), int(x[2]), x[3]))
with open(f"{OUT}/chm13_rule_fit.tsv", "w") as f:
    f.write("chrom\tmask_start\tmask_end\tactive_hor_start\tactive_hor_end\trule_start\trule_end\tmask_windows\trule_windows\tshared\tjaccard\n")
    T = [0, 0, 0]; AH = [0, 0]
    for c in sorted(MASK, key=lambda c: (len(c), c)):
        (ms, me), = MASK[c]; a0, a1 = ACEN[c]; s, e = block(CS[c], a0, a1)
        L = max(me, e) + W; wm, wr, wa = windows(L, [(ms, me)]), windows(L, [(s, e)]), windows(L, [(a0, a1)])
        T[0] += len(wm); T[1] += len(wr); T[2] += len(wm & wr); AH[0] += len(wa); AH[1] += len(wm & wa)
        f.write(f"{c}\t{ms}\t{me}\t{a0}\t{a1}\t{s}\t{e}\t{len(wm)}\t{len(wr)}\t{len(wm & wr)}\t{len(wm & wr) / len(wm | wr):.3f}\n")
log(f"CHM13 rule fit: mask windows {T[0]}, rule windows {T[1]}, shared {T[2]} ({T[2] / T[0]:.4f} of mask), rule only {T[1] - T[2]};"
    f" active HOR alone: {AH[0]} windows, shared {AH[1]} ({AH[1] / T[0]:.4f} of mask)")
SRC = {}
for l in open(NAMES):
    x = l.split()
    if len(x) >= 2 and "#" in x[0]: SRC[x[0]] = x[1]
log(f"names: {len(SRC)} query -> source rows")
cw = open(f"{OUT}/cen_windows.tsv", "w")
cw.write("tag\tquery\tsource\tlength\tchm13_mask\tchm13_mask_windows\tactive_hor_span\town_mask\town_mask_windows\tshared\tonly_chm13\tonly_own\tactive_hor_windows_kept_by_chm13_mask\n")
for spec in SPECS:
    tag, fai, cs, sm = spec.split(":")
    Q = [(l.split("\t")[0], int(l.split("\t")[1])) for l in open(fai)]
    R, A = {}, {}
    for l in open(cs):
        x = l.rstrip("\n").split("\t"); s, c, h = x[0].split("."); src = f"{s}#{HN[h]}#{c}"
        if s != sm: sys.exit(f"ERROR sample {s} in {cs}, expected {sm}")
        R.setdefault(src, []).append((int(x[1]), int(x[2]), x[3]))
        if x[3].startswith("active_hor"): a = A.get(src, (1 << 40, 0)); A[src] = (min(a[0], int(x[1])), max(a[1], int(x[2])))
    chroms = [q.split("#")[2] for q, _ in Q]
    if len(set(chroms)) != len(chroms): sys.exit(f"ERROR {fai}: more than one contig per chromosome, a chromosome-keyed BED is not exact")
    log(f"{tag}: {fai} {len(Q)} contigs, cenSat {cs} ({sum(len(v) for v in R.values())} rows, {len(A)} contigs with an active HOR)")
    tot = [0, 0, 0, 0]
    with open(f"{OUT}/{tag}.own_cen.bed", "w") as bed:
        for q, L in Q:
            c = q.split("#")[2]; src = SRC.get(q, q)
            if src not in A: sys.exit(f"ERROR no active HOR on {src} (query {q})")
            a0, a1 = A[src]
            if a1 - a0 > 10_000_000: sys.exit(f"ERROR active-HOR span {a1 - a0} bp on {src}: check the annotation")
            s, e = block(R[src], a0, a1)
            if e > L: sys.exit(f"ERROR own mask end {e} beyond {q} length {L}")
            bed.write(f"{c}\t{s}\t{e}\tCentromere\n")
            wo, wn, wa = windows(L, MASK.get(c, [])), windows(L, [(s, e)]), windows(L, [(a0, a1)])
            tot[0] += len(wo); tot[1] += len(wn); tot[2] += len(wo & wn); tot[3] += len(wa - wo)
            cw.write(f"{tag}\t{q}\t{src}\t{L}\t{';'.join(f'{x}-{y}' for x, y in MASK.get(c, [])) or '-'}\t{len(wo)}\t{a0}-{a1}\t{s}-{e}\t{len(wn)}\t"
                     f"{len(wo & wn)}\t{len(wo - wn)}\t{len(wn - wo)}\t{len(wa - wo)}\n")
            log(f"  {q} (source {src}, {L} bp): CHM13 mask {MASK.get(c)} drops {len(wo)} windows; active HOR {a0}-{a1}; own mask {s}-{e}"
                f" ({e - s} bp) drops {len(wn)}; shared {len(wo & wn)}; active-HOR windows the CHM13 mask left in {len(wa - wo)}")
    log(f"{tag} total: CHM13 mask drops {tot[0]} windows, own mask {tot[1]}, shared {tot[2]}, active-HOR windows the CHM13 mask left in {tot[3]}")
cw.close(); log("DONE")
