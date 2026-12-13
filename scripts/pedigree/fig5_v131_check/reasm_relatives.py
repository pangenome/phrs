#!/usr/bin/env python3
"""Relatives check of one local-reassembly candidate (rule 'relatives do not contradict'): old and new window between the cuts +- 5 kb
(check.tsv, new_window.fa, window.fa) aligned with minimap2 2.28 -cx asm5 to each relative's v1.3.1 diploid (longref/SM.dip.fa); per
relative haplotype the best primary hit (most matches) of old and of new: matches, NM, query coverage. A relative copy that matches old
with fewer NM than new at equal coverage contradicts the piece. usage: reasm_relatives.py CHECK_DIR CORES SM [SM ...]   out: CHECK_DIR/relatives.tsv"""
import sys, subprocess, tempfile, collections
O, C, *REL = sys.argv[1:]; MM = "/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2"
seq = lambda f: "".join(open(f).read().split("\n")[1:])
ck = dict(l.split() for l in open(f"{O}/check.tsv")); L, R = map(int, ck["cut_window"].split("-")); qL, qR = map(int, ck["cut_contig"].split("-"))
W, N = seq(f"{O}/window.fa"), seq(f"{O}/new_window.fa"); old, new = W[max(0, L - 5000):R + 5000], N[max(0, L - 5000):L + qR - qL + 5000]
T = tempfile.mkdtemp(dir="/scratch/guarracino/tmp/phrs", prefix="rrel."); open(f"{T}/q.fa", "w").write(f">old\n{old}\n>new\n{new}\n")
out = ["relative_contig\tquery\tquery_len\tmatches\tNM\tquery_cov"]
for sm in REL:
    best = {}
    for l in subprocess.run(f"taskset -c {C} {MM} -cx asm5 -t 16 --secondary=no longref/{sm}.dip.fa {T}/q.fa", shell=True, capture_output=True, text=True, check=True).stdout.splitlines():
        x = l.split("\t"); hp = "#".join(x[5].split("#")[:2]); k = (hp, x[0]); nm = int([f for f in x[12:] if f.startswith("NM:i:")][0][5:])
        b = best.setdefault(k, [x[5], 0, 0, 0]); b[1] += int(x[9]); b[2] += nm; b[3] += int(x[3]) - int(x[2])
    for (hp, q), (c, m, nm, cov) in sorted(best.items()): out.append(f"{c}\t{q}\t{len(old) if q == 'old' else len(new)}\t{m}\t{nm}\t{cov}")
open(f"{O}/relatives.tsv", "w").write("\n".join(out) + "\n"); print("\n".join(out))
