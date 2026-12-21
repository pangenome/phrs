"""Second, independent count of the 29 bp TERRA promoter unit: longest tandem run (matches 26-32 bp apart) that starts in the first 2 kb inside the telomere.
Columns per flank and mismatch limit d (3, 5, 7): n = non-overlapping matches in 2 kb, run = units in the longest tandem run. usage: tandem29.py SEG.fa THREADS"""
import sys, numpy as np, multiprocessing as mp
from numpy.lib.stride_tricks import sliding_window_view as swv
U = b"GGCGCGCCTCTCTGCGCCTGCGCCGGCGC"; C = bytes.maketrans(b"ACGTN", b"TGCAN"); K = len(U)
def one(x):
    n, t = x; t = t if "_parm" in n else t[::-1].translate(C)
    A = swv(np.frombuffer(t[:4000], np.uint8), K); out = [n]
    m = np.minimum((A != np.frombuffer(U, np.uint8)).sum(1), (A != np.frombuffer(U[::-1].translate(C), np.uint8)).sum(1))
    for d in (3, 5, 7):
        hits, i = [], 0
        while i < len(m):  # leftmost match, then the next one that does not overlap it
            if m[i] <= d: hits.append(i); i += K
            else: i += 1
        best = run = 0; prev = -99; start = 0
        for h in hits:
            if h - prev <= K + 3: run += 1
            else: run, start = 1, h
            prev = h
            if start < 2000: best = max(best, run)
        out += [sum(h < 2000 for h in hits), best]
    return "\t".join(map(str, out))
def fa(p):
    for r in open(p, "rb").read().split(b">")[1:]:
        h, _, s = r.partition(b"\n"); yield h.decode().strip(), s.replace(b"\n", b"").upper()
if __name__ == "__main__":
    print("target\tn3\trun3\tn5\trun5\tn7\trun7")
    with mp.Pool(int(sys.argv[2])) as p:
        for l in p.imap(one, fa(sys.argv[1]), 32): print(l)
