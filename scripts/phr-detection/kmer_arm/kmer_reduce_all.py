#!/usr/bin/env python3
"""Reduce `mash dist -d D TARGETS QUERIES` (stdin) for the all-vs-all call: per query window, the distinct target flanks with a window
within D, per arm. Only the query's own flank is skipped (other haplotypes of the same sample count, as in the paper's all-vs-all).
usage: mash dist ... | kmer_reduce_all.py QLIST OUT_TSV      out: window, arms (arm:n distinct flanks, '.' if none); every QLIST window gets a row.
Window name = SAMPLE#HAP#CONTIG:S-E_chrN_(p|q)arm|i|start."""
import sys, re, datetime
QL, OUT = sys.argv[1:3]
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
P = re.compile(r"^(.+_(chr[0-9XY]+)_(p|q)arm)\|\d+\|\d+$")
Q = [l.strip() for l in open(QL) if l.strip()]; hits = {}; n = ns = 0
for l in sys.stdin:
    r, q = l.split("\t", 2)[:2]; n += 1
    mr = P.match(r); qf = q.rsplit("|", 2)[0]
    if mr.group(1) == qf: ns += 1; continue
    hits.setdefault(q, {}).setdefault(mr.group(2) + mr.group(3), set()).add(mr.group(1))
with open(OUT, "w") as o:
    o.write("window\tarms\n")
    for q in Q: o.write(f"{q}\t{','.join(f'{a}:{len(s)}' for a, s in sorted(hits.get(q, {}).items())) or '.'}\n")
log(f"{n} mash pairs read ({ns} with the query's own flank, skipped), {len(Q)} query windows, {len(hits)} with a hit, wrote {OUT}")
