#!/usr/bin/env python3
"""Exact extent of the base differences between the released and the patch1 sequence of one change.

usage: extent_check.py SAMTOOLS RELEASE_FA PATCH1_FA CONTIG ORIG_START ORIG_END FINAL_START FINAL_END [PAD]
Takes released [orig_start - PAD, orig_end + PAD) and patch1 [final_start - PAD, final_end + PAD) (PAD default 2000), trims the common prefix
and suffix, and prints the first and last differing positions on both assemblies next to the table interval.
"""
import subprocess, sys
S, RF, FF, C = sys.argv[1:5]; o0, o1, f0, f1 = map(int, sys.argv[5:9]); PAD = int(sys.argv[9]) if len(sys.argv) > 9 else 2000
def get(fa, a, b): return "".join(subprocess.run([S, "faidx", fa, f"{C}:{a + 1}-{b}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:]).upper()
r, f = get(RF, o0 - PAD, o1 + PAD), get(FF, f0 - PAD, f1 + PAD)
p = 0
while p < min(len(r), len(f)) and r[p] == f[p]: p += 1
s = 0
while s < min(len(r), len(f)) - p and r[-1 - s] == f[-1 - s]: s += 1
print(f"{C}: table release [{o0}, {o1}) patch1 [{f0}, {f1}); differing stretch release [{o0 - PAD + p}, {o0 - PAD + len(r) - s}) patch1 [{f0 - PAD + p}, {f0 - PAD + len(f) - s})")
print(f"  bases past the table interval: release left {max(0, o0 - (o0 - PAD + p))}, right {max(0, o0 - PAD + len(r) - s - o1)}")
