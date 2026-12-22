#!/usr/bin/env python3
"""Direct check of the runs of the pedigree scan: is the transmitted sequence of every run on the parent's own copy of the same chromosome?
Two methods without the scan's aligner and mapping filter. (1) Letters: the whole run, or else its 2 kb windows, is searched exactly on both
parental copies of the same chromosome and the longest hit is extended letter by letter on both sides to the first difference
(own_exact_bp, whole_run_exact, windows_exact of windows). (2) minimap2 2.28 -x asm5 of the run against both copies of the same chromosome and of the
donor chromosome: differences = substitutions and gap bases of the best alignment plus the run bases outside it.
verdict: inherited = identical, or fewer differences from the own chromosome than from the donor; other = the donor is closer; PAR1 = chrX run on chrY.
usage: runs_direct_check.py NAME=RUNS_TSV=QUERY_FA=TARGET_FA ... > TABLE   (env MM minimap2, TMPD scratch; RUNS_TSV: *.whole_genome_ribbon_runs.tsv)"""
import collections, csv, os, re, subprocess as sp, sys, time
from multiprocessing import Pool
MM, TMP = os.environ["MM"], os.environ["TMPD"]; W = 2000; C = bytes.maketrans(b"ACGTN", b"TGCAN")
log = lambda *a: print(time.strftime("[%F %T %Z]"), *a, file=sys.stderr, flush=True)
ch = lambda n: re.split("[#_]", n)[-1]
fai = lambda f: {x[0]: tuple(map(int, x[1:5])) for x in (l.split("\t") for l in open(f + ".fai"))}
def seq(f, i, n, s=0, e=None):
    L, o, b, w = i[n]; e = min(L, e or L)
    with open(f, "rb") as h: h.seek(o + s // b * w + s % b); r = h.read((e // b * w + e % b) - (s // b * w + s % b))
    return r.replace(b"\n", b"").upper()
def ext(a, b, i, j, S=1 << 16):  # equal letters of a[i:] and b[j:]
    n = 0
    while True:
        x, y = a[i + n:i + n + S], b[j + n:j + n + S]; k = min(len(x), len(y))
        if x[:k] == y[:k]:
            n += k
            if k < S: return n
        else:
            lo, hi = 0, k
            while hi - lo > 1: mid = (lo + hi) // 2; lo, hi = (mid, hi) if x[:mid] == y[:mid] else (lo, mid)
            return n + lo
def letters(a):
    (nm, qf, tf, c), R = a; qi, ti = fai(qf), fai(tf); q = seq(qf, qi, [x for x in qi if ch(x) == c][0]); qr = q[::-1]; B = {r: (0, "", 0) for r in R}; ex = {r: set() for r in R}; wh = {r: 0 for r in R}
    for h in (x for x in ti if ch(x) == c):
        p = seq(tf, ti, h)
        for r in R:
            s, e = r[:2]; full = False
            for w0, w1 in [(s, e)] + [(x, min(x + W, e)) for x in range(s, e, W)]:
                i = p.find(q[w0:w1])
                if w1 - w0 == e - s and i >= 0: full = True; wh[r] = 1
                elif i >= 0 or full: ex[r].add(w0)
                if i >= 0:
                    n = w1 - w0 + ext(q, p, w1, i + w1 - w0) + ext(qr, p[max(0, i - 20000000):i][::-1], len(q) - w0, 0)
                    if n > B[r][0]: B[r] = (n, h, i)
    return [((nm, c) + r, (B[r][0], B[r][1], B[r][2], wh[r], len(ex[r]))) for r in R]
def align(a):
    (nm, qf, tf, c, o), R = a; qi, ti = fai(qf), fai(tf); n = [x for x in qi if ch(x) == c][0]; t = f"{TMP}/{nm}.{c}.{o}"
    with open(t + ".t.fa", "wb") as f:
        for h in ti:
            if ch(h) in (c, o): f.write(b">" + h.encode() + b"\n" + seq(tf, ti, h) + b"\n")
    with open(t + ".q.fa", "wb") as f:
        for r in R: f.write(f">{r[0]}-{r[1]}\n".encode() + seq(qf, qi, n, *r[:2]) + b"\n")
    b = collections.defaultdict(dict); p = sp.run([MM, "-cx", "asm5", "-N", "50", "-p", "0.1", "-t", "2", t + ".t.fa", t + ".q.fa"], capture_output=True, text=True, check=True).stdout
    for l in p.splitlines():
        x = l.split("\t"); d = int(x[1]) - (int(x[3]) - int(x[2])) + int(next(y for y in x if y.startswith("NM:i:"))[5:]); k = "own" if ch(x[5]) == c else "donor"
        if d < b[x[0]].get(k, (10**9,))[0]: b[x[0]][k] = (d, x[5], int(x[7]))
    os.remove(t + ".t.fa"); return [((nm, c) + r, b[f"{r[0]}-{r[1]}"]) for r in R]
if __name__ == "__main__":
    A, G, I = collections.defaultdict(list), collections.defaultdict(list), []
    for x in sys.argv[1:]:
        nm, rf, qf, tf = x.split("="); k = 0
        for r in csv.DictReader(open(rf), delimiter="\t"):
            c, o = r["query_chrom"], r["target_chrom"]; u = (int(r["query_start"]), int(r["query_end"]), o, r["run_id"], r["category"]); A[(nm, qf, tf, c)].append(u); G[(nm, qf, tf, c, o)].append(u); I.append((nm, c) + u); k += 1
        log(f"{nm}: {k} runs from {rf}, query {qf}, target {tf}")
    with Pool(max(4, len(os.sched_getaffinity(0)))) as P:
        a = P.map_async(letters, sorted(A.items(), key=lambda x: -len(x[1])), 1); b = P.map_async(align, G.items(), 1); L = dict(x for y in a.get() for x in y); M = dict(x for y in b.get() for x in y)
    log("letters", len(L), "alignments", len(M)); print("transmission", "run_id", "category", "query_chrom", "query_start", "query_end", "donor_chrom", "whole_run_exact", "windows", "windows_exact", "own_exact_bp", "own_seq", "own_exact_start", "own_differences", "donor_differences", "verdict", sep="\t"); K = collections.Counter()
    for k in sorted(I):
        nm, c, s, e, o, rid, cat = k; n, h, i, w, ne = L[k]; d = [M[k].get(z, (e - s,))[0] for z in ("own", "donor")]; assert not w or d[0] == 0, k
        v = "PAR1" if {c, o} == {"chrX", "chrY"} else "inherited" if w or d[0] < d[1] else "other"; K[nm, v] += 1; nw = -(-(e - s) // W)
        print(nm, rid, cat, c, s, e, o, w, nw, nw if w else ne, n, h, i, *d, v, sep="\t")
    log(dict(K))
