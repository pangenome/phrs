#!/usr/bin/env python3
"""Is a PacBio run a second consensus (ccs, 5mC, rawData, older DeepConsensus) of SMRT cells we already have?

usage: smrt_cell_match.py SAMTOOLS CAND_SAM RUN PERSON DC_BAM [DC_BAM ...] > rows   (log on stderr)
CAND_SAM: about 600 reads of the candidate run aligned with minimap2 to the person's released diploid. For each primary record with
MAPQ >= 20, a DC_BAM read (primary, same strand) "matches" when both aligned ends are within 50 bp: the same molecule read twice.
Reads of different molecules share both ends within 50 bp with a probability near 0.002 x 0.005 at 40x. One row per DC_BAM:
run, person, dc_run, tested reads, matched reads, fraction.
"""
import collections, os, subprocess, sys, tempfile
S, SAM, RUN, SM = sys.argv[1:5]; BAMS = sys.argv[5:]; T = 50
q = []
for l in open(SAM):
    if l[0] == "@": continue
    x = l.split("\t"); f = int(x[1])
    if f & 0x904 or int(x[4]) < 20: continue
    n = 0
    for k, op in __import__("re").findall(r"(\d+)([MIDNSHP=X])", x[5]):
        if op in "MDN=X": n += int(k)
    q.append((x[2], int(x[3]) - 1, int(x[3]) - 1 + n, bool(f & 16)))
if len(q) < 100: sys.exit(f"ERROR {RUN}: only {len(q)} reads with MAPQ >= 20")
with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as b:
    for c, s, e, _ in q: b.write(f"{c}\t{max(0, s - T)}\t{s + T}\n")
for bam in BAMS:
    idx = collections.defaultdict(list)
    for l in subprocess.run([S, "view", "-F", "0x904", "-M", "-L", b.name, bam], capture_output=True, text=True, check=True).stdout.splitlines():
        x = l.split("\t"); n = 0
        for k, op in __import__("re").findall(r"(\d+)([MIDNSHP=X])", x[5]):
            if op in "MDN=X": n += int(k)
        idx[x[2]].append((int(x[3]) - 1, int(x[3]) - 1 + n, bool(int(x[1]) & 16)))
    m = sum(any(abs(a - s) <= T and abs(z - e) <= T and r == st for a, z, r in idx[c]) for c, s, e, st in q)
    print(f"{RUN}\t{SM}\t{os.path.basename(bam).split('.')[0]}\t{len(q)}\t{m}\t{m / len(q):.3f}", flush=True)
os.unlink(b.name)
