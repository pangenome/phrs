#!/usr/bin/env python3
"""Synteny of the PAN011 h2 chr9q end in 1 kb bins, from one whole alignment per pair (not window by window).

usage: synteny_windows.py SEQS_FA OUT_TSV
SEQS_FA = endfix_figdata_<version>/seqs.fa. Pairs (query -> target): released 9q -> released PAN011 h1 chr1p, released 9q -> corrected 9q,
corrected 9q -> PAN027 (mother) h2 chr9q. minimap2 -cx asm20 --cs; records of >= 10 kb on the query taken longest first, a record is skipped when it
overlaps (query) one already taken. Each query bin of 1 kb (by distance to the query tip) gets the target coordinates of its first and last aligned
base and its differences (substitutions + indel events). out: pair, q_from_tip_start, q_from_tip_end, t_start, t_end (0-based on the target
piece), strand, differences, aligned_bp. Log on stderr: records used and differences per pair.
"""
import collections, os, re, subprocess, sys, tempfile
SEQS, OUT = sys.argv[1:3]; BIN, MINQ = 1000, 10000
PAIRS = [("rel_vs_chr1p", "rel_PAN011_h2_chr9q", "rel_PAN011_h1_chr1p"), ("rel_vs_cor", "rel_PAN011_h2_chr9q", "cor_PAN011_h2_chr9q"),
         ("cor_vs_mother", "cor_PAN011_h2_chr9q", "PAN027_h2_chr9q")]
def log(m): print(m, file=sys.stderr, flush=True)
def fa(n): return subprocess.run(["samtools", "faidx", SEQS, n], capture_output=True, text=True, check=True).stdout
w = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", "/tmp"))
with open(OUT, "w") as o:
    o.write("pair\tq_from_tip_start\tq_from_tip_end\tt_start\tt_end\tstrand\tdifferences\taligned_bp\n")
    for pair, qn, tn in PAIRS:
        open(f"{w}/q.fa", "w").write(fa(qn)); open(f"{w}/t.fa", "w").write(fa(tn))
        out = subprocess.run(["minimap2", "-cx", "asm20", "--cs", "-t", "8", f"{w}/t.fa", f"{w}/q.fa"], capture_output=True, text=True, check=True).stdout
        taken, bins = [], collections.defaultdict(lambda: [None, None, 0, 0, None])  # bin -> t_first, t_last, differences, aligned, strand
        for f in sorted((l.split("\t") for l in out.splitlines()), key=lambda f: -int(f[10])):
            L, qs, qe, st, ts = int(f[1]), int(f[2]), int(f[3]), f[4], int(f[7])
            if qe - qs < MINQ: log(f"{pair}: skip record shorter than {MINQ} bp: query {qs}-{qe} target {f[7]}-{f[8]}"); continue
            if any(qs < b and a < qe for a, b in taken): continue
            taken.append((qs, qe)); log(f"{pair}: query {qs}-{qe} {st} target {f[7]}-{f[8]} matches {f[9]}/{f[10]}")
            qp, tp = 0, ts  # qp counts query bases in target orientation from the start of the aligned block
            def qpos(p): return qs + p if st == "+" else qe - 1 - p
            def put(p, t, d, a):
                k = (L - 1 - qpos(p)) // BIN; b = bins[k]
                b[0] = t if b[0] is None else b[0]; b[1] = t; b[2] += d; b[3] += a; b[4] = st
            for op, s in re.findall(r"([:*+\-~])([0-9a-z]+)", [x for x in f if x.startswith("cs:Z:")][0][5:]):
                if op == ":":
                    for i in range(int(s)): put(qp, tp, 0, 1); qp += 1; tp += 1
                elif op == "*": put(qp, tp, 1, 1); qp += 1; tp += 1
                elif op == "+":
                    put(qp, tp, 1, 0); qp += len(s)
                elif op == "-": put(qp, tp, 1, 0); tp += len(s)
                else: sys.exit(f"ERROR cs op {op}")
        for k in sorted(bins):
            t0, t1, d, a, st = bins[k]
            o.write(f"{pair}\t{(k + 1) * BIN}\t{k * BIN}\t{min(t0, t1)}\t{max(t0, t1) + 1}\t{st}\t{d}\t{a}\n")
        log(f"{pair}: {len(bins)} bins of {BIN} bp aligned, {sum(b[2] for b in bins.values())} differences")
for f in os.listdir(w): os.remove(f"{w}/{f}")
os.rmdir(w); log(f"wrote {OUT}")
