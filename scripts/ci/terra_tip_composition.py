#!/usr/bin/env python3
"""Sequence composition of the first 50 kb inside each telomere-anchored window (TERRA section, Results and Methods).

Input: FASTA of 50 kb end segments cut from hprcv2.1Mb.telo_500kb_trimmed.fa.gz (p arm: window bases 1-50,000;
q arm: bases 450,001-500,000), names as in the window FASTA plus ':start-end' from samtools faidx.
Distance from the telomere: p arm = position in the segment, q arm = 50,000 - position.
Per window and distance interval we write: GC fraction (G+C over A+C+G+T), CpG observed/expected
(CG * L / (C * G), L = A+C+G+T), CpG island call (O/E > 0.6 and GC > 0.55), (TTAGGG)+(CCCTAA) units per kb
(non-overlapping matches, both strands), low-complexity fraction (positions covered by a 6-mer that occurs at least
twice in the same interval), the fraction of 6-mer occurrences that repeat an earlier 6-mer of the same interval
(1 - distinct / total; both low-complexity measures grow with interval length, compare equal-length intervals) and
N fraction.
usage: terra_tip_composition.py SEGMENTS.fa OUT.tsv THREADS
"""
import re, sys, time
from collections import Counter
from multiprocessing import Pool

SEG = 50_000
INTERVALS = [(0, 2), (2, 4), (2, 5), (2, 6), (5, 10), (6, 10), (10, 20), (20, 22), (20, 40), (20, 50), (48, 50)]  # kb from the telomere
TEL = re.compile(r"TTAGGG|CCCTAA")
NAME = re.compile(r"^(.*_(chr[0-9XY]+)_(parm|qarm)):(\d+)-(\d+)$")


def log(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", file=sys.stderr, flush=True)


def metrics(s):
    a, c, g, t = s.count("A"), s.count("C"), s.count("G"), s.count("T")
    n = len(s) - a - c - g - t
    acgt = a + c + g + t
    gc = (c + g) / acgt if acgt else float("nan")
    cg = s.count("CG")
    oe = cg * acgt / (c * g) if c and g else float("nan")
    units = len(TEL.findall(s)) / (len(s) / 1000)
    kc = Counter(s[i:i + 6] for i in range(len(s) - 5))
    cov = bytearray(len(s))
    for i in range(len(s) - 5):
        k = s[i:i + 6]
        if kc[k] >= 2 and "N" not in k:
            cov[i:i + 6] = b"\x01" * 6
    lc = sum(cov) / len(s)
    nk = sum(v for k, v in kc.items() if "N" not in k)
    lc_dup = 1 - sum(1 for k in kc if "N" not in k) / nk if nk else float("nan")
    return gc, oe, int(oe > 0.6 and gc > 0.55), units, lc, lc_dup, n / len(s)


def work(rec):
    name, seq = rec
    m = NAME.match(name)
    if not m:
        raise ValueError(f"unparsable segment name {name}")
    win, arm, kind = m.group(1), m.group(2) + ("_p" if m.group(3) == "parm" else "_q"), m.group(3)
    if len(seq) != SEG:
        raise ValueError(f"{name}: segment length {len(seq)} != {SEG}")
    seq = seq.upper()
    rows = []
    for lo, hi in INTERVALS:
        s = seq[lo * 1000:hi * 1000] if kind == "parm" else seq[SEG - hi * 1000:SEG - lo * 1000]
        rows.append([win, arm, f"{lo}-{hi}"] + [f"{v:.6g}" for v in metrics(s)])
    return rows


def records(path):
    name, chunks = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(chunks)
            name, chunks = line[1:].strip(), []
        else:
            chunks.append(line.strip())
    if name:
        yield name, "".join(chunks)


def main():
    fa, out, threads = sys.argv[1], sys.argv[2], int(sys.argv[3])
    log(f"start: segments {fa}, out {out}, threads {threads}, intervals {INTERVALS}")
    n = 0
    with open(out, "w") as fo, Pool(threads) as pool:
        fo.write("window\tarm\tinterval_kb\tgc\tcpg_oe\tisland\ttelo_units_per_kb\tlowcomplex_frac\tlowcomplex_dup_frac\tn_frac\n")
        for rows in pool.imap(work, records(fa), chunksize=20):
            for r in rows:
                fo.write("\t".join(r) + "\n")
            n += 1
            if n % 2000 == 0:
                log(f"{n} windows")
    log(f"done: {n} windows written to {out}")


if __name__ == "__main__":
    main()
