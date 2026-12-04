#!/usr/bin/env python3
"""How much of each replaced interval was already identical: replaced span vs minimal span.

usage: replaced_vs_minimal.py CHANGE_SEQS_FA NATURE_TSV OUT_TSV
CHANGE_SEQS_FA (change_seqs.sbatch): released [orig_start, orig_end) and corrected [final_start, final_end) per change.
prefix/suffix = identical bases at the two borders of the replaced interval (common prefix, then common suffix of the rest);
core = what is left (minimal span: first to last differing base). Inside the core, edlib global alignment: difference events,
longest identical run, clusters of differences separated by >= GAP identical bases. Log on stderr: totals per class.
"""
import collections, re, sys, edlib
FA, NAT, OUT = sys.argv[1:4]; GAP = 1000
def log(m): print(m, file=sys.stderr, flush=True)
seq, k = {}, None
for l in open(FA):
    l = l.rstrip("\n")
    if l.startswith(">"): k = l[1:]; seq[k] = []
    else: seq[k].append(l)
seq = {k: "".join(v).upper() for k, v in seq.items()}
cls = {}
for l in open(NAT):
    f = l.rstrip("\n").split("\t")
    if f[0] == "version": h = f; continue
    r = dict(zip(h, f)); cls[f"{r['version']}|{r['change_id']}|{r['contig']}"] = (r["class"], r["step"])
with open(OUT, "w") as o:
    o.write("key\tstep\tclass\treplaced_rel_bp\treplaced_cor_bp\tidentical_prefix\tidentical_suffix\tcore_rel_bp\tcore_cor_bp\tdiff_events\tlongest_identical_run_in_core\tclusters_gap1kb\n")
    tot = collections.defaultdict(lambda: [0, 0, 0, 0])
    for key, (c, st) in cls.items():
        a, b = seq[f"{key}|rel"], seq[f"{key}|cor"]; p = 0
        while p < min(len(a), len(b)) and a[p] == b[p]: p += 1
        s = 0
        while s < min(len(a), len(b)) - p and a[-1 - s] == b[-1 - s]: s += 1
        ca, cb = a[p:len(a) - s], b[p:len(b) - s]; ev, run, cl = 0, 0, 0
        if ca and cb:
            cig = edlib.align(cb, ca, mode="NW", task="path")["cigar"]; last = None
            for n, op in re.findall(r"(\d+)([=XID])", cig):
                n = int(n)
                if op == "=": run = max(run, n); last = n if last is None else last + n; continue
                ev += 1 if op in "ID" else n
                if last is None or last >= GAP: cl += 1
                last = 0
        elif ca or cb: ev, cl = 1, 1
        o.write(f"{key}\t{st}\t{c}\t{len(a)}\t{len(b)}\t{p}\t{s}\t{len(ca)}\t{len(cb)}\t{ev}\t{run}\t{cl}\n")
        t = tot[c]; t[0] += 1; t[1] += len(a); t[2] += p + s; t[3] += len(ca)
    for c, (n, r, x, m) in sorted(tot.items()): log(f"{c}: {n} changes, replaced {r} bp, identical at the borders {x} bp, minimal span {m} bp")
log(f"wrote {OUT}")
