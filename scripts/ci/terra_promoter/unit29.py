"""Non-overlapping ungapped matches of the 29 bp TERRA promoter unit (repeated unit of the CHM13 Xq promoter, chrX:154255311-154256622) inside each telomere, both strands.
Per flank: count with <= d mismatches, d = 3..10, for matches whose telomere-side base lies in the first 2 kb and in the first 10 kb, and the same for a shuffled unit.
usage: unit29.py SEGMENTS_10kb.fa THREADS > out.tsv"""
import sys, time, numpy as np, multiprocessing as mp
U = "GGCGCGCCTCTCTGCGCCTGCGCCGGCGC"; DS = range(3, 11)
rc = lambda s: s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
SH = "".join(np.random.default_rng(1).permutation(list(U)))
def fa(p):
    n, s = None, []
    for l in open(p):
        if l[0] == ">":
            if n: yield n, "".join(s)
            n, s = l[1:].strip(), []
        else: s.append(l.strip().upper())
    yield n, "".join(s)
def mm(u, T): return sum((T[i:len(T) - len(u) + 1 + i] != ord(c)).astype(np.int8) for i, c in enumerate(u))
def count(pos):
    n, last = 0, -99
    for p in pos:
        if p >= last + len(U): n += 1; last = p
    return n
def one(x):
    n, t = x; t = t if "_parm" in n else rc(t)  # position 0 = telomere side
    T = np.frombuffer(t.encode(), np.uint8); out = [n]
    for u in (U, SH):
        m = np.minimum(mm(u, T), mm(rc(u), T))
        for d in DS:
            p = np.flatnonzero(m <= d); out += [count(p[p < 2000]), count(p)]
    return "\t".join(map(str, out))
if __name__ == "__main__":
    log = lambda s: sys.stderr.write(f"[{time.strftime('%F %T %Z')}] {s}\n"); log(f"unit {U} shuffled {SH}")
    print("\t".join(["target"] + [f"{k}_d{d}_{r}" for k in ("unit", "shuf") for d in DS for r in ("2kb", "10kb")]))
    with mp.Pool(int(sys.argv[2])) as pool:
        for i, l in enumerate(pool.imap(one, fa(sys.argv[1]), 32), 1): print(l)
    log(f"done {i} targets")
