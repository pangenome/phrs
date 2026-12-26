"""Telomeric arrays next to a run of Ns, in whole assemblies: every contig of 1 Mb or more, both strands, any distance from the ends.
An array is a stretch of 200-bp steps whose 1-kb window has >= 90% of the bases in perfect hexamers of one strand. We keep arrays that lie 2 kb or more from both contig ends and have a run of Ns within 1 kb.
A chromosome begins at a CCCTAA array and ends at a TTAGGG array, so a CCCTAA array after a run of Ns, or a TTAGGG array before one, leaves the sequence on the other side of the run outside the chromosome.
usage: bgzip -dc ASSEMBLY.fa.gz | internal_telomeres.py NAME
A line per array: ARRAY, assembly, contig, contig length, start, end (0-based), repeat, length and distance of the run of Ns before it, the same after it ("0 ." = none). Last line: TOTAL, assembly, contigs, bases, runs of Ns, arrays of any place."""
import re, sys
A = sys.argv[1]; REP = ("CCCTAA", "TTAGGG"); H = {k: re.compile("(?=" + "|".join((k * 2)[i:i + 6] for i in range(6)) + ")") for k in REP}; tot = [0, 0, 0, 0]
def arrays(s, k):
    p = 0; out = []
    while (i := s.find(k * 8, p)) >= 0:
        lo = max(0, i - 30000); w = s[lo:i + 60000]; cov = bytearray(len(w)); run = []
        for m in H[k].finditer(w): cov[m.start():m.start() + 6] = b"\1" * 6
        for j in range(0, len(w) - 999, 200):
            if sum(cov[j:j + 1000]) >= 900: run = [run[0] if run else j, j + 1000]
            else:
                if run and run[1] > i - lo: break
                run = []
        if run and run[1] > i - lo and run[0] <= i - lo + 1000: out.append((lo + run[0], lo + run[1])); p = max(i + 48, lo + run[1])
        else: p = i + 48
    return out
def contig(n, s):
    if len(s) < 1000000: return
    s = s.upper(); N = [m.span() for m in re.finditer("N+", s)]; tot[0] += 1; tot[1] += len(s); tot[2] += len(N)
    for k in REP:
        for a, b in sorted(set(arrays(s, k))):
            if a < 2000 or len(s) - b < 2000: continue
            tot[3] += 1; before = [(y - x, a - y) for x, y in N if -200 <= a - y <= 1000]; after = [(y - x, x - b) for x, y in N if -200 <= x - b <= 1000]
            if before or after: print("ARRAY", A, n, len(s), a, b, k, *(before[-1] if before else (0, ".")), *(after[0] if after else (0, ".")), sep="\t")
n = None; buf = []
for l in sys.stdin:
    if l[0] == ">":
        if n: contig(n, "".join(buf))
        n = l[1:].split()[0]; buf = []
    else: buf.append(l.rstrip("\n"))
contig(n, "".join(buf)); print("TOTAL", A, *tot, sep="\t")
