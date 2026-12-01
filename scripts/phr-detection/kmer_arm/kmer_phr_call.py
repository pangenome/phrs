#!/usr/bin/env python3
"""Alignment-free PHR call from the mash reference stage (kmer_chunk.sbatch, chunk_*.ref.tsv).
usage: kmer_phr_call.py FAI PAPER_LEN_TSV OUT_PREFIX D STOP CHUNK.ref.tsv...
Window i of a flank = 5 kb at i*5 kb from the telomere (q arms reverse-complemented by kmer_windows.py).
A window passes when its closest window of another chromosome, in a reference flank of another sample, is at mash distance <= D
(other_best and other_arm from kmer_reduce.py ref mode). Windows dropped for N (no row) fail.
Scan from the telomere as find-multichr-regions-incremental.py does: failing windows are kept pending, a pass adds them,
STOP consecutive failures end the scan. PHR = first to last passing window. Windows past (L-5000)//5000+1 are ignored (partial).
Out: OUT_PREFIX.tsv (per flank: mash call, paper call), OUT_PREFIX.arms.tsv (per arm counts). Log to stderr."""
import sys, re, glob, collections, datetime
FAI, PAPER, OUT, D, STOP = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5]); FILES = sys.argv[6:]
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
P = re.compile(r"^((([^#]+)#[^#]+)#[^:]+:\d+-\d+_(chr[0-9XY]+)_(p|q)arm)\|(\d+)\|\d+$")
log(f"FAI {FAI}, paper {PAPER}, out {OUT}, D {D}, stop {STOP}, {len(FILES)} chunk files")
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
pas = collections.defaultdict(dict); arms_hit = collections.defaultdict(dict); nrow = npass = nsame = nbad = 0
for f in FILES:
    for l in open(f):
        if l.startswith("window\t"): continue
        w, own, oa, ob, na = l.rstrip("\n").split("\t"); m = P.match(w)
        if not m: raise SystemExit(f"FATAL: bad window name {w} in {f}")
        fl, ch, i = m.group(1), m.group(4), int(m.group(6)); nrow += 1
        ok = ob != "NA" and float(ob) <= D
        if ok and oa[:-1] == ch:  # best other arm is the other arm of the same chromosome: the paper counts chromosomes,
            nsame += 1; ok = int(na) >= (3 if own != "NA" else 2)  # so pass only if n_arms shows a third arm (own, same-chr other, another)
        pas[fl][i] = ok; npass += ok
        if ok: arms_hit[fl][i] = oa
log(f"{nrow} window rows, {len(pas)} flanks, {npass} pass, {nsame} best-other on the same chromosome (pass only with another chromosome in n_arms)")
paper = {}
for l in open(PAPER):
    f = l.rstrip("\n").split("\t")
    if f[0] == "seq": continue
    paper[f[0]] = 0 if f[3] == "." else int(f[4]) - int(f[3])
log(f"paper call: {len(paper)} flanks, {sum(v > 0 for v in paper.values())} with PHR")
miss = [fl for fl in pas if fl not in L]
if miss: raise SystemExit(f"FATAL: {len(miss)} flanks not in FAI, e.g. {miss[:3]}")
arm_n = collections.Counter(); arm_m = collections.Counter(); arm_p = collections.Counter()
with open(OUT + ".tsv", "w") as o:
    o.write("flank\tarm\tlength\tn_windows\tn_rows\tmash_start\tmash_end\tmash_len\tpaper_len\tarms_involved\n")
    for fl in sorted(pas):
        m = P.match(fl + "|0|0"); arm = m.group(4) + m.group(5); nw = (L[fl] - 5000) // 5000 + 1; p = pas[fl]
        first = last = None; fail = 0
        for i in range(nw):
            if p.get(i, False):
                if first is None: first = i
                last = i; fail = 0
            else:
                fail += 1
                if fail >= STOP: break
        ml = 0 if first is None else (last - first + 1) * 5000
        inv = sorted({arms_hit[fl][i] for i in range(first, last + 1) if i in arms_hit[fl]}) if first is not None else []
        pl = paper.get(fl, "NA")
        o.write(f"{fl}\t{arm}\t{L[fl]}\t{nw}\t{sum(1 for i in p if i < nw)}\t{'.' if first is None else first * 5000}\t{'.' if first is None else (last + 1) * 5000}\t{ml}\t{pl}\t{','.join(inv) or '.'}\n")
        arm_n[arm] += 1; arm_m[arm] += ml > 0; arm_p[arm] += pl != "NA" and pl > 0
with open(OUT + ".arms.tsv", "w") as o:
    o.write("arm\tn_flanks\tmash_phr\tpaper_phr\n")
    for a in sorted(arm_n, key=lambda a: (len(a), a)): o.write(f"{a}\t{arm_n[a]}\t{arm_m[a]}\t{arm_p[a]}\n")
nm = sum(arm_m.values()); npp = sum(arm_p.values())
log(f"flanks {sum(arm_n.values())}: mash PHR {nm}, paper PHR {npp} (flanks without a paper row: {sum(1 for fl in pas if fl not in paper)})")
for k in (1, 5, 10):
    log(f"arms with >= {k} PHR flanks: mash {sum(v >= k for v in arm_m.values())}, paper {sum(v >= k for v in arm_p.values())} of {len(arm_n)}")
log(f"wrote {OUT}.tsv and {OUT}.arms.tsv")
