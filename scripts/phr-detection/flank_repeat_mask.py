#!/usr/bin/env python3
"""Repeat mask of telomere-anchored flanks from the RepeatMasker BED of their assembly (R1-M8: repeat-masked PHR call).
Flank names are SAMPLE#HAP#CONTIG:START-END_chrN_[pq]arm with START-END 1-based inclusive on the contig.
Writes, for every flank of FAI whose haplotype is HAP (SAMPLE#H), the RepeatMasker rows that overlap it, clipped and in
flank coordinates (0-based, half-open): flank, start, end, mask class. Mask classes:
  sat  class Satellite (TAR1 and the other subtelomeric and centromeric satellites)
  tel  Simple_repeat whose unit is a rotation of TTAGGG or CCCTAA (interstitial telomeric sequence)
  te   class SINE, LINE, LTR, DNA, Retroposon or RC
Other rows are not written. Logs rows read, kept per class and flanks without any row.
usage: flank_repeat_mask.py FAI HAP RM_BED_GZ OUT_TSV"""
import gzip, re, sys, collections, time
fai, hap, rm, out = sys.argv[1:5]
log = lambda m: print(f"[{time.strftime('%F %T')}] {hap} {m}", file=sys.stderr, flush=True)
rot = lambda u: {u[i:] + u[:i] for i in range(len(u))}
TEL = {f"({u})n" for u in rot("TTAGGG") | rot("CCCTAA")}
TE = {"SINE", "LINE", "LTR", "DNA", "Retroposon", "RC"}
fl = collections.defaultdict(list)  # contig -> [(start0, end0, flank)]
for l in open(fai):
    n = l.split("\t")[0]
    if not n.startswith(hap + "#"): continue
    m = re.match(r"^(.+):(\d+)-(\d+)_chr[0-9XY]+_[pq]arm$", n)
    if not m: sys.exit(f"FATAL flank name not parsed: {n}")
    fl[m.group(1)].append((int(m.group(2)) - 1, int(m.group(3)), n))
log(f"inputs fai {fai} rm {rm}; flanks {sum(map(len, fl.values()))} on {len(fl)} contigs")
if not fl: sys.exit(f"FATAL no flank of {hap} in {fai}")
nrow = 0; kept = collections.Counter(); seen = set()
with gzip.open(rm, "rt") as f, open(out, "w") as o:
    for l in f:
        nrow += 1; c = l.rstrip("\n").split("\t")
        if c[0] not in fl: continue
        name, cls = c[3], c[6]
        k = "sat" if cls == "Satellite" else "tel" if cls == "Simple_repeat" and name in TEL else "te" if cls in TE else None
        if k is None: continue
        s, e = int(c[1]), int(c[2])
        for fs, fe, n in fl[c[0]]:
            if s < fe and e > fs:
                o.write(f"{n}\t{max(s, fs) - fs}\t{min(e, fe) - fs}\t{k}\n"); kept[k] += 1; seen.add(n)
allfl = {n for v in fl.values() for *_, n in v}
log(f"rows read {nrow}, written {dict(kept)}; flanks with >= 1 masked row {len(seen)} of {len(allfl)}; without: {sorted(allfl - seen)[:5]}")
