#!/usr/bin/env python3
"""One row per SAM record (samtools view output on stdin): where the read aligns and how much of it is clipped.

usage: samtools view ... | sam_reads.py LABEL > TSV   (header written when the env var HEADER=1)
out: label, read, flag, contig, ref_start (0-based), ref_end, mapq, read_len, clip_left, clip_right (S or H, reference
orientation), strand, nm (NM tag, NA when absent). Records without a CIGAR (unmapped) are skipped and counted on stderr.
"""
import os, re, sys
lab = sys.argv[1]; n = skip = 0
if os.environ.get("HEADER") == "1": print("label\tread\tflag\tcontig\tref_start\tref_end\tmapq\tread_len\tclip_left\tclip_right\tstrand\tnm")
for l in sys.stdin:
    f = l.split("\t", 6)
    if f[5] == "*": skip += 1; continue
    ops = [(int(k), op) for k, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5])]
    rl = sum(k for k, op in ops if op in "MI=XSH"); ref = sum(k for k, op in ops if op in "MD=XN")
    cl = ops[0][0] if ops[0][1] in "SH" else 0; cr = ops[-1][0] if ops[-1][1] in "SH" else 0
    a = int(f[3]) - 1; fl = int(f[1]); nm = re.search(r"\tNM:i:(\d+)", "\t" + f[6])
    print(f"{lab}\t{f[0]}\t{fl}\t{f[2]}\t{a}\t{a + ref}\t{f[4]}\t{rl}\t{cl}\t{cr}\t{'-' if fl & 16 else '+'}\t{nm.group(1) if nm else 'NA'}"); n += 1
print(f"{lab}: {n} records, {skip} without CIGAR", file=sys.stderr)
