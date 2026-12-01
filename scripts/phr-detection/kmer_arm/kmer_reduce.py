#!/usr/bin/env python3
"""Reduce `mash dist -d D` output (stdin) to one row per query window.
usage: mash dist ... | kmer_reduce.py QLIST OUT_TSV ref|self [MINSEP=3]
ref  : refs are windows of the reference flanks; the same sample is skipped. Per query: own_best (smallest distance to a window of its own arm, NA if none <= D),
       other_arm and other_best (smallest distance to a window of any other arm), n_arms (arms with a hit <= D, own included),
       arms (arm:n for every arm with a hit <= D, n = distinct reference flanks; '.' if none).
self : q vs q; pairs of windows of the same flank whose index differs by >= MINSEP. Per query: dup_best (smallest distance), dup_idx (index of that window), dup_n.
QLIST: query window names in order (every window gets a row). Window name = SAMPLE#HAP#CONTIG:S-E_chrN_(p|q)arm|i|start."""
import sys, re, collections, datetime
QL, OUT, MODE = sys.argv[1:4]; MS = int(sys.argv[4]) if len(sys.argv) > 4 else 3
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
P = re.compile(r"^(([^#]+)#[^#]+#[^:]+:\d+-\d+_(chr[0-9XY]+)_(p|q)arm)\|(\d+)\|\d+$")
def parse(n):
    m = P.match(n); return m.group(1), m.group(2), m.group(3) + m.group(4), int(m.group(5))
Q = [l.strip() for l in open(QL) if l.strip()]; best = {}; hits = {}; n = 0
for l in sys.stdin:
    f = l.split("\t"); r, q, d = f[0], f[1], float(f[2]); n += 1
    rf, rs, ra, ri = parse(r); qf, qs, qa, qi = parse(q)
    if MODE == "ref":
        if rs == qs: continue
        b = best.setdefault(q, {}); b[ra] = min(b.get(ra, 9), d); hits.setdefault(q, {}).setdefault(ra, set()).add(rf)
    else:
        if rf != qf or abs(ri - qi) < MS: continue
        c = best.setdefault(q, []); c.append((d, ri))
with open(OUT, "w") as o:
    if MODE == "ref":
        o.write("window\town_best\tother_arm\tother_best\tn_arms\tarms\n")
        for q in Q:
            qa = parse(q)[2]; b = best.get(q, {}); own = b.get(qa); oth = sorted((d, a) for a, d in b.items() if a != qa)
            o.write(f"{q}\t{'NA' if own is None else own}\t{oth[0][1] if oth else 'NA'}\t{oth[0][0] if oth else 'NA'}\t{len(b)}\t{','.join(f'{a}:{len(r)}' for a, r in sorted(hits.get(q, {}).items())) or '.'}\n")
    else:
        o.write("window\tdup_best\tdup_idx\tdup_n\n")
        for q in Q:
            c = sorted(best.get(q, []))
            o.write(f"{q}\t{c[0][0] if c else 'NA'}\t{c[0][1] if c else 'NA'}\t{len(c)}\n")
log(f"{MODE}: {n} mash pairs read, {len(Q)} query windows, {len(best)} with a hit, wrote {OUT}")
