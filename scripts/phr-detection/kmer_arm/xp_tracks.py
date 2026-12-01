#!/usr/bin/env python3
"""Tracks of PAR1 p-arm flanks around the 61 bp minisatellite, and a test of how much of a target's array each partner covers.
usage: xp_tracks.py FASTA.gz ARRAYS.tsv PAF_DIR PER_WINDOW.tsv CALLS.tsv TARGETS OUT_PREFIX   (samtools in PATH)
ARRAYS.tsv: xp_array61.py output for all X and Y p-arm flanks (flank, start_kb, end_kb, length_kb). TARGETS: flank names to draw.
OUT.bins.tsv: flank, bin_kb (1 kb, 0-150), fraction of positions whose 12-mer recurs 58-64 or 119-125 bp downstream.
OUT.windows.tsv: flank, window_kb, X and Y partner flanks with >= 3 kb aligned in the window (target PAF), paper pass (w500all per-window).
OUT.flanks.tsv: flank, array start/end/length, paper PHR, mash PHR.
OUT.cover.tsv: target, partner, partner array length, bp of the target array covered by the partner's alignments (union), for every X/Y partner
with an alignment overlapping the target array."""
import sys, gzip, subprocess, collections
FA, ARR, PD, PW, CALLS, TG, OUT = sys.argv[1:8]
arr = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:] for l in open(ARR)}
tg = [l.strip() for l in open(TG) if l.strip()]
calls = {}
for l in open(CALLS):
    c = l.rstrip("\n").split("\t")
    if c[0] != "flank": calls[c[0]] = (c[8], c[5])
pw = collections.defaultdict(dict)
for l in open(PW):
    c = l.rstrip("\n").split("\t")
    if c[0] in arr and c[0] != "seq": pw[c[0]][int(c[5]) // 1000] = c[10]
ob = open(OUT + ".bins.tsv", "w"); ow = open(OUT + ".windows.tsv", "w"); of = open(OUT + ".flanks.tsv", "w"); oc = open(OUT + ".cover.tsv", "w")
ob.write("flank\tbin_kb\tfrac61\n"); ow.write("flank\twindow_kb\tX\tY\tpaper_pass\n"); of.write("flank\tarray_start_kb\tarray_end_kb\tarray_kb\tpaper_phr\tmash_phr\n")
oc.write("target\ttarget_array_kb\tpartner\tpartner_array_kb\tcovered_kb\n")
for fl in tg:
    s = "".join(subprocess.run(["samtools", "faidx", FA, f"{fl}:1-151200"], check=True, capture_output=True, text=True).stdout.split("\n")[1:]).upper()
    for b in range(150):
        seg = s[b * 1000:(b + 1) * 1000 + 200]; n = 0
        for i in range(0, 1000, 5):
            w = seg[i:i + 12]
            if len(w) == 12 and any(seg[i + p:i + p + 12] == w for p in list(range(58, 65)) + list(range(119, 126))): n += 1
        ob.write(f"{fl}\t{b}\t{n / 200:.3f}\n")
    a0, a1, al = arr[fl]; pl, ml = calls[fl]
    of.write(f"{fl}\t{a0}\t{a1}\t{al}\t{pl}\t{ml}\n")
    win = collections.defaultdict(lambda: {"X": set(), "Y": set()}); cov = collections.defaultdict(list)
    A0, A1 = (int(a0) * 1000, int(a1) * 1000) if a0 != "." else (None, None)
    paf = f"{PD}/hprcv2.1Mb.telo_500kb_trimmed.all-vs-{fl.translate(str.maketrans(':@#-', '____'))}.paf.gz"
    for l in gzip.open(paf, "rt"):
        c = l.split("\t"); q = c[0]
        if not (q.endswith("_chrX_parm") or q.endswith("_chrY_parm")) or q == fl: continue
        ts, te = int(c[7]), int(c[8]); ch = "X" if q.endswith("_chrX_parm") else "Y"
        for w in range(ts // 5000, min(30, (te - 1) // 5000 + 1)):
            if min(te, w * 5000 + 5000) - max(ts, w * 5000) >= 3000: win[w][ch].add(q)
        if A0 is not None and ts < A1 and te > A0: cov[q].append((max(ts, A0), min(te, A1)))
    for w in range(30): ow.write(f"{fl}\t{w * 5}\t{len(win[w]['X'])}\t{len(win[w]['Y'])}\t{pw[fl].get(w * 5, 'NA')}\n")
    for q, iv in cov.items():
        iv.sort(); tot = 0; cs, ce = iv[0]
        for s0, e0 in iv[1:]:
            if s0 > ce: tot += ce - cs; cs, ce = s0, e0
            else: ce = max(ce, e0)
        tot += ce - cs
        oc.write(f"{fl}\t{al}\t{q}\t{arr[q][2] if q in arr else 'NA'}\t{tot / 1000:.1f}\n")
for o in (ob, ow, of, oc): o.close()
print(f"{len(tg)} targets done", file=sys.stderr)
