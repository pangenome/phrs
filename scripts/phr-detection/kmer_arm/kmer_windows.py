#!/usr/bin/env python3
"""Cut flanks into windows, telomere first, for mash.
usage: kmer_windows.py FASTA.gz NAMES WINDOW OUT.fa [MIN_ACGT=0.8]   (samtools in PATH; FASTA bgzip + .fai; NAMES one flank per line)
Flank names SAMPLE#HAP#CONTIG:START-END_chrN_(parm|qarm). q arms are reverse-complemented so that window 0 is next to the telomere.
Window i = bases [i*WINDOW, (i+1)*WINDOW), a last partial window is kept if >= WINDOW/2. A window with < MIN_ACGT of A/C/G/T is dropped.
Record name: <flank>|<i>|<start bp from the telomere>. Log: flanks, windows kept, windows dropped (N)."""
import sys, subprocess, datetime
F, NAMES, W, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]; MIN = float(sys.argv[5]) if len(sys.argv) > 5 else 0.8
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
RC = str.maketrans("ACGTN", "TGCAN"); nf = kept = dropN = 0
def emit(nm, seq, o):
    global nf, kept, dropN
    nf += 1
    if nm.endswith("_qarm"): seq = seq.translate(RC)[::-1]
    for i in range(0, len(seq), W):
        w = seq[i:i + W]
        if len(w) < W // 2: break
        if (len(w) - w.count("N")) / len(w) < MIN: dropN += 1; continue
        o.write(f">{nm}|{i // W}|{i}\n{w}\n"); kept += 1
p = subprocess.Popen(["samtools", "faidx", F, "-r", NAMES], stdout=subprocess.PIPE, text=True); nm = None; buf = []
with open(OUT, "w") as o:
    for l in p.stdout:
        if l[0] == ">":
            if nm: emit(nm, "".join(buf).upper(), o)
            nm, buf = l[1:].strip(), []
        else: buf.append(l.strip())
    if nm: emit(nm, "".join(buf).upper(), o)
if p.wait(): sys.exit("FATAL samtools faidx failed")
log(f"{NAMES}: {nf} flanks, window {W} bp, {kept} windows kept, {dropN} dropped (< {MIN} ACGT)")
