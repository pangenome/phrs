#!/usr/bin/env python3
"""Where each base of the PAN011 h2 chr9q tail comes from: sites where the tail agrees with only one of two candidate sources.

usage: tail_origin_sites.py SEQS_FA PIECES_FA OUT_TSV
SEQS_FA: rel_PAN011_h2_chr9q and cor_PAN011_h2_chr9q (last 300 kb, endfix_figdata/seqs.fa).
PIECES_FA: PAN027#2#chr9:135916881-136216880 (mother h2 = the chr9q she got from PAN011, last 300 kb) and PAN011#1#chr1:1-160000 (h1 chr1p, first 160 kb).
Each tail is aligned to each source (minimap2 -cx asm20 --cs; records taken longest first, a record is skipped when it overlaps one already
taken). A difference = a mismatch or an indel at a tail position. Informative site = tail position covered by both alignments
where exactly one source differs. out: seq, dist_to_tip (bp), agrees_with (chr9q_PAN027_h2 or chr1p_PAN011_h1); counts per 10 kb on stderr.
"""
import collections, os, re, subprocess, sys, tempfile
SEQS, PIECES, OUT = sys.argv[1:4]
SRC = {"chr9q_PAN027_h2": "PAN027#2#chr9:135916881-136216880", "chr1p_PAN011_h1": "PAN011#1#chr1:1-160000"}
def log(m): print(m, file=sys.stderr, flush=True)
def fa(p, name): return subprocess.run(["samtools", "faidx", p, name], capture_output=True, text=True, check=True).stdout
def diffs(q, t):
    out = subprocess.run(["minimap2", "-cx", "asm20", "--cs", "-t", "8", t, q], capture_output=True, text=True, check=True).stdout
    cov, d, L = set(), set(), None
    for f in sorted((l.split("\t") for l in out.splitlines()), key=lambda f: -int(f[10])):
        L, qs, qe, st = int(f[1]), int(f[2]), int(f[3]), f[4]
        if any(p in cov for p in range(qs, qe, 500)): log(f"  skip overlapping record {q} {qs}-{qe} vs {f[5]}"); continue
        pos, dd = 0, set()
        for op, s in re.findall(r"([:*+\-~])([0-9a-z]+)", [x for x in f if x.startswith("cs:Z:")][0][5:]):
            if op == ":": pos += int(s)
            elif op == "*": dd.add(pos); pos += 1
            elif op == "+": dd.add(pos); pos += len(s)
            elif op == "-": dd.add(pos)
            else: sys.exit(f"ERROR unexpected cs op {op}")
        d |= {qs + p if st == "+" else qe - 1 - p for p in dd}; cov |= set(range(qs, qe))
        log(f"  {os.path.basename(q)} {qs}-{qe} {st} vs {f[5]}:{f[7]}-{f[8]} matches {f[9]}/{f[10]}")
    if L is None: sys.exit(f"ERROR no alignment of {q} to {t}")
    return L, cov, d
w = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", "/tmp"))
for k, n in SRC.items(): open(f"{w}/{k}.fa", "w").write(fa(PIECES, n))
with open(OUT, "w") as o:
    o.write("seq\tdist_to_tip\tagrees_with\n")
    for s in ("rel_PAN011_h2_chr9q", "cor_PAN011_h2_chr9q"):
        open(f"{w}/{s}.fa", "w").write(fa(SEQS, s)); r = {k: diffs(f"{w}/{s}.fa", f"{w}/{k}.fa") for k in SRC}
        L = r["chr9q_PAN027_h2"][0]; both = r["chr9q_PAN027_h2"][1] & r["chr1p_PAN011_h1"][1]
        a9 = sorted(p for p in r["chr1p_PAN011_h1"][2] - r["chr9q_PAN027_h2"][2] if p in both)
        a1 = sorted(p for p in r["chr9q_PAN027_h2"][2] - r["chr1p_PAN011_h1"][2] if p in both)
        for p in a9: o.write(f"{s}\t{L - p}\tchr9q_PAN027_h2\n")
        for p in a1: o.write(f"{s}\t{L - p}\tchr1p_PAN011_h1\n")
        c = collections.Counter(((L - p) // 10000, 9) for p in a9) + collections.Counter(((L - p) // 10000, 1) for p in a1)
        log(f"{s}: {len(both)} bp aligned to both, sites agreeing only with chr9q_PAN027_h2 {len(a9)}, only with chr1p_PAN011_h1 {len(a1)}")
        log("  per 10 kb from the tip (chr9q, chr1p): " + " ".join(f"{k * 10}-{k * 10 + 10}kb:{c[(k, 9)]},{c[(k, 1)]}" for k in range(16)))
for f in os.listdir(w): os.remove(f"{w}/{f}")
os.rmdir(w); log(f"wrote {OUT}")
