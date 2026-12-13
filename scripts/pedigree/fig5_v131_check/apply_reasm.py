#!/usr/bin/env python3
"""Apply accepted local-reassembly pieces to a v1.3.2 haplotype (plan step 7, user 2026-12-09: apply at the end, then QV).
usage: apply_reasm.py HAP OUT_FA [check]   (run in washu_v131; 'check' writes nothing but the report)
in: v132_work/reasm/accepted.tsv (hap, contig, v131_start, v131_end 1-based, new_length, evidence, dir), v132_work/full/HAP.fa,
    v132_work/full/HAP.chain (target v1.3.1, query v1.3.2), v132_work/full/HAP.edits.vcf.gz, DIR/new_window.fa + check.tsv + window.fa.
per piece: v1.3.1 interval -> v1.3.2 interval through the chain (both ends must fall inside ungapped blocks); the 5 kb next to each end in
v1.3.2 must equal the contig's 5 kb flanks, or, when a v1.3.2 edit lies in those 5 kb (kept: it is outside the piece), the 1 kb next to
the junction must be equal (else stop); v1.3.2 edits inside the interval are listed (the piece
replaces them). out: OUT_FA (+ .fai by the caller) and OUT_FA.report.tsv."""
import sys, gzip, datetime
H, OF = sys.argv[1:3]; CHECK = len(sys.argv) > 3 and sys.argv[3] == "check"
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", flush=True)
fa = lambda p: "".join(open(p).read().split("\n")[1:])
import os
P = [l.rstrip("\n").split("\t") for l in open(os.environ.get("ACCEPTED", "v132_work/reasm/accepted.tsv"))][1:]  # ACCEPTED: trial list (2026-12-10)
P = [p for p in P if p[0] == H]
if not P: sys.exit(f"ERROR no accepted piece for {H}")
def blocks(c):
    out = []
    with open(f"v132_work/full/{H}.chain") as f:
        on = False
        for x in f:
            x = x.split()
            if not x: continue
            if x[0] == "chain": on = x[2] == c; t, q = int(x[5]), int(x[10]); continue
            if on:
                n = int(x[0]); out.append((t, t + n, q))
                if len(x) == 3: t += n + int(x[1]); q += n + int(x[2])
    return out
def lift(B, p):  # 1-based v1.3.1 -> 1-based v1.3.2, must be inside a block
    for a, b, q in B:
        if a < p <= b: return q + p - a
    sys.exit(f"ERROR position {p} not in an ungapped chain block")
E = [l.split("\t") for l in gzip.open(f"v132_work/full/{H}.edits.vcf.gz", "rt") if l[0] != "#"]
seqs, order, name = {}, [], None
for l in open(f"v132_work/full/{H}.fa"):
    if l[0] == ">": name = l[1:].split()[0]; order.append(name); seqs[name] = []
    else: seqs[name].append(l.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
rep = []; plan = []
for h, c, s, e, nl, ev, d in P:
    s, e, nl = int(s), int(e), int(nl); B = blocks(c); s2, e2 = lift(B, s), lift(B, e + 1) - 1  # e + 1: a v1.3.2 insertion right after base e belongs to the replaced interval (2026-12-12)
    ck = dict(l.split() for l in open(f"{d}/check.tsv")); L, R = map(int, ck["cut_window"].split("-"))
    new = fa(f"{d}/new_window.fa"); piece = new[L:L + nl]; lf, rf = new[L - 5000:L], new[L + nl:L + nl + 5000]
    S = seqs[c]; okl, okr = S[s2 - 1 - 5000:s2 - 1] == lf, S[e2:e2 + 5000] == rf
    okl = okl or (S[s2 - 1 - 1000:s2 - 1] == lf[-1000:] and any(s2 - 5000 <= int(x[1]) < s2 for x in E if x[0] == c))
    okr = okr or (S[e2:e2 + 1000] == rf[:1000] and any(e2 < int(x[1]) <= e2 + 5000 for x in E if x[0] == c))
    inside = [x for x in E if x[0] == c and s2 <= int(x[1]) <= e2]
    near = [x for x in E if x[0] == c and (s2 - 5000 <= int(x[1]) < s2 or e2 < int(x[1]) <= e2 + 5000)]
    log(f"{c} v1.3.1 {s:,}-{e:,} -> v1.3.2 {s2:,}-{e2:,} ({e2 - s2 + 1:,} bp) -> piece {len(piece):,} bp; flanks equal left {okl} right {okr}; v1.3.2 edits inside {len(inside)} ({', '.join(sorted(set(x[7].strip().split('SRC=')[1] for x in inside)))}), within 5 kb outside {len(near)}")
    rep.append((c, s, e, s2, e2, e2 - s2 + 1, len(piece), okl, okr, len(inside), len(near)))
    if not (okl and okr): sys.exit(f"ERROR {c}: v1.3.2 flank differs from the contig flank (edits near the piece: {len(near)})")
    plan.append((c, s2, e2, piece))
with open(OF + ".report.tsv", "w") as f:
    f.write("contig\tv131_start\tv131_end\tv132_start\tv132_end\tv132_len\tpiece_len\tleft_flank_equal\tright_flank_equal\tedits_inside\tedits_within_5kb\n")
    [f.write("\t".join(map(str, r)) + "\n") for r in rep]
if CHECK: log("check only: nothing written"); sys.exit(0)
for c, s2, e2, piece in sorted(plan, key=lambda x: -x[1]): seqs[c] = seqs[c][:s2 - 1] + piece + seqs[c][e2:]
with open(OF, "w") as f:
    for n in order: f.write(f">{n}\n"); [f.write(seqs[n][i:i + 80] + "\n") for i in range(0, len(seqs[n]), 80)]
log(f"wrote {OF}")
