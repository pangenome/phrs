#!/usr/bin/env python3
"""Candidate regions for local reassembly (plan step 7): dense clusters of Merqury error k-mers (k-mers in the assembly and absent from the reads).
usage: reasm_candidates.py MERQURY_DIR FAI_DIR OUT_TSV [MIN_PER_10KB=200]   (run in washu_v131)
in: MERQURY_DIR/SM/SM_hapN_only.bed.gz (8 haplotypes), FAI_DIR/HAP.fa.fai. 10 kb windows with >= MIN error k-mers; adjacent windows merged.
out: hap, contig, start, end (1-based, window bounds), windows, error_kmers, distance to the nearer contig end, contig length."""
import sys, gzip, collections, datetime
MD, FD, O = sys.argv[1:4]; MIN = int(sys.argv[4]) if len(sys.argv) > 4 else 200
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", flush=True)
rows = []
for sm in ("PAN010", "PAN011", "PAN027", "PAN028"):
    for h in (1, 2):
        H = f"{sm}#{h}"; L = {l.split()[0]: int(l.split()[1]) for l in open(f"{FD}/{H}.fa.fai")}
        W = collections.Counter(); n = 0
        for l in gzip.open(f"{MD}/{sm}/{sm}_hap{h}_only.bed.gz", "rt"):
            c, s = l.split()[:2]; W[(c, int(s) // 10000)] += 1; n += 1
        sel = sorted(k for k in W if W[k] >= MIN); reg = []
        for c, w in sel:
            if reg and reg[-1][0] == c and reg[-1][2] == w - 1: reg[-1][2] = w; reg[-1][3] += W[(c, w)]; reg[-1][4] += 1
            else: reg.append([c, w, w, W[(c, w)], 1])
        for c, a, b, k, nw in reg:
            s, e = a * 10000 + 1, min((b + 1) * 10000, L[c]); rows.append((H, c, s, e, nw, k, min(s - 1, L[c] - e), L[c]))
        log(f"{H}: error k-mers {n:,}; windows >= {MIN}: {len(sel)}; regions {len(reg)} holding {sum(r[3] for r in reg):,}")
with open(O, "w") as f:
    f.write("hap\tcontig\tstart\tend\twindows\terror_kmers\tdist_to_end\tcontig_len\n")
    for r in sorted(rows, key=lambda r: -r[5]): f.write("\t".join(map(str, r)) + "\n")
log(f"wrote {O}: {len(rows)} regions")
