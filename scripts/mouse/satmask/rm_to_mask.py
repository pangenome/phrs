#!/usr/bin/env python3
"""Satellite mask from a RepeatMasker .out of the mouse 1 Mb trimmed flanks.
Satellite = RepeatMasker class/family with a '/'-separated part starting with 'Satellite' (major, minor and other satellite families of the library).
Writes: OUT.flank.bed (flank name, 0-based start, end, repeat name, class), OUT.chrom.bed (Hi-C cooler chromosome:
B6#1#chrN -> chrN_PATERNAL, CAST#2#chrN -> chrN_MATERNAL, absolute 0-based coordinates; flank name start is 1-based),
OUT.per_flank.tsv (flank, length, satellite bp, fraction, p/q), OUT.classes.tsv (bp per class over all flanks),
and the hard-masked FASTA (satellite bases -> N) on stdout-free path OUT.masked.fa.
usage: rm_to_mask.py RM_OUT FLANKS_FA(.gz) OUT_PREFIX"""
import sys, gzip, re, collections, time
log = lambda m: print(time.strftime("%Y-%m-%d %H:%M:%S"), m, file=sys.stderr, flush=True)
rmout, fa, pre = sys.argv[1:4]
op = gzip.open if fa.endswith(".gz") else open
seqs, order, name = {}, [], None
for l in op(fa, "rt"):
    if l.startswith(">"):
        name = l[1:].split()[0]; seqs[name] = []; order.append(name)
    else:
        seqs[name].append(l.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
log(f"{len(seqs)} flanks, {sum(map(len, seqs.values()))} bp from {fa}")
iv = collections.defaultdict(list); cls_bp = collections.Counter(); nrec = nsat = 0
for i, l in enumerate(open(rmout)):
    c = l.split()
    if i < 3 or not c or not c[0].isdigit():
        continue
    nrec += 1
    q, s, e, rep, cl = c[4], int(c[5]), int(c[6]), c[9], c[10]
    if q not in seqs:
        raise SystemExit(f"FATAL RepeatMasker query {q} not in the FASTA (names cut at 50 characters?)")
    cls_bp[cl] += e - s + 1
    if any(t.startswith("Satellite") for t in cl.split("/")):  # Satellite, Satellite/centr, Tandem_Repeat/Satellite (Dfam 4.0 naming)
        iv[q].append((s - 1, e, rep, cl)); nsat += 1
log(f"{nrec} RepeatMasker records, {nsat} satellite records")
if nsat == 0: raise SystemExit("FATAL no satellite record: check the class names in the .out")
def merge(x):
    out = []
    for s, e in sorted(x):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
P = re.compile(r"^(B6#1|CAST#2)#(chr[0-9XY]+)_([pq])arm:(\d+)-(\d+)$")
hap = {"B6#1": "PATERNAL", "CAST#2": "MATERNAL"}
with open(pre + ".flank.bed", "w") as fb, open(pre + ".chrom.bed", "w") as cb, open(pre + ".per_flank.tsv", "w") as pf, open(pre + ".masked.fa", "w") as mf:
    pf.write("flank\tarm\tlength\tsatellite_bp\tsatellite_fraction\n")
    for q in order:
        m = P.match(q)
        if not m: raise SystemExit(f"FATAL unexpected flank name {q}")
        off = int(m.group(4)) - 1; chrom = f"{m.group(2)}_{hap[m.group(1)]}"
        if int(m.group(5)) - off != len(seqs[q]):
            raise SystemExit(f"FATAL {q}: name span {int(m.group(5)) - off} != sequence length {len(seqs[q])}")
        for s, e, rep, cl in sorted(iv[q]): fb.write(f"{q}\t{s}\t{e}\t{rep}\t{cl}\n")
        mm = merge([(s, e) for s, e, _, _ in iv[q]]); bp = sum(e - s for s, e in mm)
        for s, e in mm: cb.write(f"{chrom}\t{off + s}\t{off + e}\n")
        sq = list(seqs[q])
        for s, e in mm: sq[s:e] = "N" * (e - s)
        sq = "".join(sq); mf.write(f">{q}\n")
        for i in range(0, len(sq), 80): mf.write(sq[i:i + 80] + "\n")
        pf.write(f"{q}\t{m.group(3)}\t{len(seqs[q])}\t{bp}\t{bp / len(seqs[q]):.4f}\n")
        log(f"  {q}: {len(iv[q])} satellite records, {bp} bp masked ({bp / len(seqs[q]):.4f})")
with open(pre + ".classes.tsv", "w") as f:
    f.write("class\tbp\n")
    for k, v in cls_bp.most_common(): f.write(f"{k}\t{v}\n")
log("done")
