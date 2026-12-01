#!/usr/bin/env python3
# usage: xp_array61.py FASTA.gz NAMES OUT.tsv   (samtools in PATH; p-arm flanks, first 250 kb from the telomere)
# 61-bp array per Xp flank: 1 kb bins of the first 250 kb where >= 30% of positions have the 12-mer recurs 58-64 or 119-125 bp downstream;
# array = the largest block of such bins allowing 1-bin gaps. Out: flank, start_kb, end_kb, length_kb.
import sys, subprocess
fa, names, out = sys.argv[1:4]
with open(out, "w") as o:
    for fl in [l.strip() for l in open(names) if l.strip()]:
        s = "".join(subprocess.run(["samtools", "faidx", fa, f"{fl}:1-250000"], check=True, capture_output=True, text=True).stdout.split("\n")[1:]).upper()
        nb = len(s) // 1000; hit = []
        for b in range(nb):
            seg = s[b * 1000:(b + 1) * 1000 + 200]; n = 0
            for i in range(0, 1000, 5):
                w = seg[i:i + 12]
                if len(w) == 12 and any(seg[i + p:i + p + 12] == w for p in list(range(58, 65)) + list(range(119, 126))): n += 1
            hit.append(n / 200 >= 0.3)
        best = (0, None, None); st = None; gap = 0
        for b in range(nb + 1):
            h = b < nb and hit[b]
            if h:
                if st is None: st = b
                last = b; gap = 0
            elif st is not None:
                gap += 1
                if gap > 1 or b == nb:
                    if last - st + 1 > best[0]: best = (last - st + 1, st, last + 1)
                    st = None; gap = 0
        o.write(f"{fl}\t{best[1] if best[1] is not None else '.'}\t{best[2] if best[2] is not None else '.'}\t{best[0]}\n")
