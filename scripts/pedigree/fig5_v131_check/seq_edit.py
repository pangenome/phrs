#!/usr/bin/env python3
"""Replace one short stretch of a contig, found by its flanks (manual fix, g1_manual_fixes.tsv step seq_edit).

usage: seq_edit.py SAMTOOLS BGZIP IN_DIR OUT_DIR CONTIG LEFT OLD RIGHT NEW
LEFT + OLD + RIGHT must occur exactly once in CONTIG of IN_DIR (forward strand, upper case), else exit; it becomes LEFT + NEW + RIGHT.
Other contigs and the other haplotype are copied unchanged, contig order kept. OUT_DIR must not exist. Log on stderr.
"""
import os, subprocess, sys
S, BG, ind, outd, C, L, O, R, N = sys.argv[1:10]
def log(m): print(m, file=sys.stderr, flush=True)
def get(fa, r): return "".join(subprocess.run([S, "faidx", fa, r], capture_output=True, text=True, check=True).stdout.split("\n")[1:])
sm, h = C.split("#")[0], C.split("#")[1]; fn = f"{sm}#{h}.fa.gz"
g = get(f"{ind}/{fn}", C); u = g.upper(); k = L + O + R; n = u.count(k)
if n != 1: sys.exit(f"ERROR {L}[{O}]{R} occurs {n} times in {C} of {ind}")
p = u.find(k) + len(L); new = g[:p] + N + g[p + len(O):]
log(f"{C}: {L}[{O}->{N}]{R} at {p} (0-based) in {ind}; length {len(g)} -> {len(new)}")
os.makedirs(outd, exist_ok=False)
names = [l.split("\t")[0] for l in open(f"{ind}/{fn}.fai")]
with subprocess.Popen([BG, "-c"], stdin=subprocess.PIPE, stdout=open(f"{outd}/{fn}", "wb"), text=True) as z:
    for c in names:
        s = new if c == C else get(f"{ind}/{fn}", c)
        z.stdin.write(f">{c}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
subprocess.run([S, "faidx", f"{outd}/{fn}"], check=True)
o = f"{sm}#{3 - int(h)}.fa.gz"
for x in (o, o + ".fai", o + ".gzi"): subprocess.run(["cp", f"{ind}/{x}", f"{outd}/{x}"], check=True)
log(f"wrote {outd}/{fn}; copied {o}")
