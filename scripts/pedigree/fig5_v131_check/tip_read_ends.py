#!/usr/bin/env python3
"""Where reads end past an anchor near a q end: read bases from the anchor to the read end (the same projection as tip_trim.py).

usage: samtools view -F 0x904 BAM CONTIG:A-A | tip_read_ends.py A LABEL > TSV   (header when the env var HEADER=1)
For each primary read whose alignment crosses 1-based reference position A: query position at A (CIGAR walk), bases from
there to the end of SEQ (SAM stores SEQ in reference orientation, so the end of SEQ faces the q telomere), the aligned
reference end, and the composition of the last 2 kb of SEQ (TTAGGG + CCCTAA fraction, A+T fraction).
out: label, read, mapq, strand, anchor_to_read_end, anchor_to_aligned_end, read_len, telo_last2k, at_last2k
"""
import os, re, sys
A, lab = int(sys.argv[1]), sys.argv[2]; n = 0
if os.environ.get("HEADER") == "1": print("label\tread\tmapq\tstrand\tanchor_to_read_end\tanchor_to_aligned_end\tread_len\ttelo_last2k\tat_last2k")
for l in sys.stdin:
    f = l.split("\t"); r, q, ref = int(f[3]), 0, int(f[3])
    for k, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
        k = int(k)
        if op in "M=X":
            if r + k > A: q += max(0, A - r); break
            r += k; q += k
        elif op in "DN": r += k
        elif op in "IS": q += k
    else: continue
    for k, op in re.findall(r"(\d+)([MDN=X])", f[5]): ref += int(k)
    s = f[9]; t = s[-2000:]; tl = (t.count("TTAGGG") + t.count("CCCTAA")) * 6 / len(t); at = (t.count("A") + t.count("T")) / len(t)
    print(f"{lab}\t{f[0]}\t{f[4]}\t{'-' if int(f[1]) & 16 else '+'}\t{len(s) - q}\t{ref - A}\t{len(s)}\t{tl:.3f}\t{at:.3f}"); n += 1
print(f"{lab}: {n} reads cross {A}", file=sys.stderr)
