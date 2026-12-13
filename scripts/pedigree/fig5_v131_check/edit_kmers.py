#!/usr/bin/env python3
"""Merqury-style check per edit (rule of 2026-12-02: a change is kept only if it does not raise Illumina error k-mers).
usage: edit_kmers.py HAP EDITS_VCF_GZ OLD_FA OUT_PREFIX
Per edit: old = OLD_FA [pos-1-20, pos-1+len(ref)+20), new = the same with REF replaced by ALT (every 21-mer touching a changed base).
meryl-lookup -existence against short/meryl/SM.k21.meryl (own Illumina reads); missing = k-mers absent from the reads.
call: better (missing_new < missing_old), worse (missing_new > missing_old), same. out: OUT_PREFIX.tsv, OUT_PREFIX.summary.tsv; log on stderr.
"""
import collections, gzip, os, subprocess, sys, tempfile, time
H, V, FA, O = sys.argv[1:5]; SM = H.split("#")[0]; F = 20
ML = "/gnu/store/8zwv41mb9sgb08652jfn9s4h697550v9-meryl-1.4.1/bin/meryl-lookup"
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
E = [l.rstrip("\n").split("\t") for l in gzip.open(V, "rt") if l[0] != "#"]; log(f"{H}: {len(E):,} edits from {V}")
seq = {}; cur = None
for l in open(FA):
    if l[0] == ">": cur = l[1:].split()[0]; seq[cur] = []
    else: seq[cur].append(l.strip())
seq = {k: "".join(v).upper() for k, v in seq.items()}
W = tempfile.mkdtemp(dir="/scratch/guarracino/tmp/phrs", prefix=f"ekm.{SM}.")
with open(f"{W}/s.fa", "w") as f:
    for i, e in enumerate(E):
        c, p, r, a = e[0], int(e[1]) - 1, e[3].upper(), e[4].upper(); s = seq[c]
        if s[p:p + len(r)] != r: log(f"ERROR REF mismatch {c}:{p + 1}"); sys.exit(1)
        old = s[max(0, p - F):p + len(r) + F]; new = s[max(0, p - F):p] + a + s[p + len(r):p + len(r) + F]
        f.write(f">{i}_old\n{old}\n>{i}_new\n{new}\n")
subprocess.run([ML, "-existence", "-sequence", f"{W}/s.fa", "-mers", f"short/meryl/{SM}.k21.meryl", "-output", f"{W}/o.txt"], check=True)
res = {}
for l in open(f"{W}/o.txt"):
    x = l.rstrip("\n").split("\t"); res[x[0]] = int(x[1]) - int(x[3])
if len(res) != 2 * len(E): log(f"ERROR meryl-lookup returned {len(res)} sequences, expected {2 * len(E)}"); sys.exit(1)
cnt = collections.Counter()
with open(f"{O}.tsv", "w") as f:
    f.write("contig\tpos\tref\talt\tsource\tmissing_old\tmissing_new\tcall\n")
    for i, e in enumerate(E):
        mo, mn = res[f"{i}_old"], res[f"{i}_new"]; call = "better" if mn < mo else "worse" if mn > mo else "same"
        src = e[7].split("SRC=")[1].split(";")[0]; cnt[(src, call)] += 1
        f.write(f"{e[0]}\t{e[1]}\t{e[3]}\t{e[4]}\t{src}\t{mo}\t{mn}\t{call}\n")
with open(f"{O}.summary.tsv", "w") as f:
    f.write("source\tcall\tedits\n")
    for k, n in sorted(cnt.items()): f.write(f"{k[0]}\t{k[1]}\t{n}\n"); log(f"{k[0]} {k[1]}: {n:,}")
for x in os.listdir(W): os.remove(f"{W}/{x}")
os.rmdir(W)
