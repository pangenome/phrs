#!/usr/bin/env python3
"""Homopolymer run length read by read, in the parent and in the child, at the runs of a family_hp.py table (child copy from the parent).
usage: run_lengths.py FAMILY.tsv PARENT_HAP CHILD_HAP SAMTOOLS OUT_PREFIX [ORIGIN=parent]
Per run: located in the parent (VCF anchor + 1) and in the child (unique exact 100 bp flanks, as family_hp.py). For each short-read CRAM
(illumina/cram/HAP.{element_cell,illumina_cell,illumina_blood}.cram, all-to-one) every primary read with MAPQ >= 1 that holds the 12 bp
before the run, the run base repeated, then the 12 bp after (exact) gives one length. Per run and dataset: reads at the parent-corrected
length (n-1 for a deletion) and at the parent-assembly length (n), and others.
out: OUT_PREFIX.tsv (one row per run x person x dataset), OUT_PREFIX.summary.tsv; log on stderr.
"""
import collections, csv, re, subprocess, sys, time
FT, P, K, ST, O = sys.argv[1:6]; ORG = sys.argv[6] if len(sys.argv) > 6 else "parent"; F, A = 100, 12
SRC = ["element_cell", "illumina_cell", "illumina_blood"]
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
rows = [r for r in csv.DictReader(open(FT), delimiter="\t") if r["child_origin"] == ORG]; log(f"{len(rows):,} runs with child origin {ORG} in {FT}")
cache = {}
def chrom(hp, c):
    if (hp, c) not in cache:
        cache.clear(); out = subprocess.run([ST, "faidx", f"illumina/ref/{hp}.decoy.fa", f"{hp}#{c}"], capture_output=True, text=True, check=True).stdout
        cache[(hp, c)] = "".join(out.split("\n")[1:]).upper()
    return cache[(hp, c)]
def lengths(hp, src, c, j, n, L, R, b):
    v = subprocess.run([ST, "view", "-F", "0x904", "-q", "1", "-T", f"illumina/ref/{hp}.decoy.fa", f"illumina/cram/{hp}.{src}.cram", f"{hp}#{c}:{j - A + 1}-{j + n + A}"], capture_output=True, text=True, check=True).stdout
    pat = re.compile(re.escape(L) + f"({b}*)" + re.escape(R)); out = collections.Counter()
    for l in v.splitlines():
        s = l.split("\t", 10)[9]; m = pat.search(s)
        if m: out[len(m.group(1))] += 1
    return out
res = []; t0 = time.time()
for i, r in enumerate(sorted(rows, key=lambda r: (r["contig"], int(r["pos"])))):
    c = r["contig"].split("#")[2]; a = int(r["pos"]); n, nc, b = int(r["parent_asm_len"]), int(r["parent_corrected_len"]), r["base"]
    sp = chrom(P, c); L, R = sp[a - A:a], sp[a + n:a + n + A]; FL, FR = sp[a - F:a], sp[a + n:a + n + F]
    for hp in (P, K):
        if hp == P: j = a
        else:
            sk = chrom(K, c); x = sk.find(FL)
            if x < 0 or sk.find(FL, x + 1) >= 0: log(f"ERROR {K} {c}:{a} flank not unique"); sys.exit(1)
            j = x + F
        nn = len(chrom(hp, c)[j:j + 200]) - len(chrom(hp, c)[j:j + 200].lstrip(b)) if hp == K else n
        for src in SRC:
            h = lengths(hp, src, c, j, nn, L, R, b)
            res.append((r["contig"], a, b, n, nc, hp, nn, src, h[nc], h[n], sum(h.values()) - h[nc] - h[n], ",".join(f"{k}:{v}" for k, v in sorted(h.items()))))
    if (i + 1) % 10 == 0: log(f"{i + 1} runs, {time.time() - t0:.0f} s")
with open(f"{O}.tsv", "w") as f:
    f.write("parent_contig\tparent_pos\tbase\tparent_asm_len\tparent_corrected_len\thap\thap_asm_len\tdataset\treads_corrected_len\treads_parent_asm_len\treads_other\tlength_histogram\n")
    for x in res: f.write("\t".join(map(str, x)) + "\n")
t = collections.defaultdict(lambda: [0, 0, 0])
for x in res:
    k = (x[5], x[7], "20+" if x[3] >= 20 else "<20"); t[k][0] += x[8]; t[k][1] += x[9]; t[k][2] += x[10]
with open(f"{O}.summary.tsv", "w") as f:
    f.write("hap\tdataset\trun\treads_corrected_len\treads_parent_asm_len\treads_other\n")
    for k in sorted(t): f.write("\t".join(k) + "\t" + "\t".join(map(str, t[k])) + "\n"); log(f"{k}: corrected {t[k][0]}, assembly {t[k][1]}, other {t[k][2]}")
