#!/usr/bin/env python3
"""Compact KaryoScope view of long flanks for plotting (run on gemini where the BEDs are).
usage: ks_bin_flanks.py OUT_TSV FASTA.gz BIN_BP CHROMOSOME.smoothed.bed [...] -- SUBTELOMERIC.smoothed.bed [...]
Flank names: contig:start-end_chrN_(parm|qarm); the telomere is at offset 0 for parm and at the flank end for qarm, positions below are
distances from the telomere. out columns: flank, length, kind, start, len, label
  kind chr   : run-length encoding of the chromosome label (HKS_human_CHM13_v2, smoothed) of each BIN_BP bin, the bin takes the label of its bp majority;
               a trailing partial bin at the far end is kept; positions without an interval are 'unannotated'
  kind TEL   : canonical or noncanonical telomere blocks of the subtelomeric set, intervals merged within 500 bp, blocks >= 500 bp
  kind TAR1  : same for TAR1
  kind N     : runs of N in the FASTA (exact)"""
import collections, gzip, re, sys, datetime
OUT, FA, B = sys.argv[1], sys.argv[2], int(sys.argv[3]); rest = sys.argv[4:]; k = rest.index("--"); CHR, SUB = rest[:k], rest[k + 1:]
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
TEL = {"canonical_telomere", "noncanonical_telomere"}
seqlen, nruns = {}, {}
nm = None; buf = []
def flush():
    if nm:
        s = "".join(buf); seqlen[nm] = len(s); nruns[nm] = [(m.start(), m.end()) for m in re.finditer("N+", s.upper())]
with gzip.open(FA, "rt") as f:
    for l in f:
        if l[0] == ">": flush(); nm, buf = l[1:].split()[0], []
        else: buf.append(l.strip())
flush(); log(f"{len(seqlen)} flanks read from {FA}, {sum(map(len, nruns.values()))} N runs")
def dist(nm, s, e):  # interval -> distance from the telomere (start, end)
    L = seqlen[nm]; return (L - e, L - s) if nm.endswith("_qarm") else (s, e)
iv = collections.defaultdict(list); n = 0
for b in CHR:
    for l in open(b):
        c, s, e, lab = l.rstrip("\n").split("\t")[:4]
        if c in seqlen: iv[c].append((int(s), int(e), lab.strip())); n += 1
log(f"{n} chromosome intervals")
sub = collections.defaultdict(list); n = 0
for b in SUB:
    for l in open(b):
        c, s, e, lab = l.rstrip("\n").split("\t")[:4]; lab = lab.strip()
        if c in seqlen and (lab in TEL or lab == "TAR1"): sub[c].append((int(s), int(e), "TEL" if lab in TEL else "TAR1")); n += 1
log(f"{n} telomere or TAR1 intervals")
miss = [c for c in seqlen if c not in iv]
if miss: sys.exit(f"FATAL: {len(miss)} flanks without chromosome intervals, e.g. {miss[:2]}")
with open(OUT, "w") as o:
    o.write("flank\tlength\tkind\tstart\tlen\tlabel\n")
    for nm in sorted(seqlen):
        L = seqlen[nm]; nb = (L + B - 1) // B; cnt = [collections.Counter() for _ in range(nb)]
        for s, e, lab in iv[nm]:
            a, z = dist(nm, s, e)
            for w in range(a // B, (z - 1) // B + 1): cnt[w][lab] += min(z, (w + 1) * B) - max(a, w * B)
        labs = [c.most_common(1)[0][0] if c else "unannotated" for c in cnt]; i = 0
        while i < nb:
            j = i
            while j + 1 < nb and labs[j + 1] == labs[i]: j += 1
            o.write(f"{nm}\t{L}\tchr\t{i * B}\t{min((j + 1) * B, L) - i * B}\t{labs[i]}\n"); i = j + 1
        for kind in ("TEL", "TAR1"):
            bl = []
            for a, z in sorted(dist(nm, s, e) for s, e, k_ in sub[nm] if k_ == kind):
                if bl and a - bl[-1][1] <= 500: bl[-1][1] = max(bl[-1][1], z)
                else: bl.append([a, z])
            for a, z in bl:
                if z - a >= 500: o.write(f"{nm}\t{L}\t{kind}\t{a}\t{z - a}\t{kind}\n")
        for s, e in nruns[nm]:
            a, z = dist(nm, s, e); o.write(f"{nm}\t{L}\tN\t{a}\t{z - a}\tN\n")
log(f"wrote {OUT}")
