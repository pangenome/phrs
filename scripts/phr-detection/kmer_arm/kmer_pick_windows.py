#!/usr/bin/env python3
"""Extract selected 5 kb windows (telomere-first index) from a bgzipped flank FASTA, for mash.
usage: kmer_pick_windows.py FASTA.gz WINDOWS.tsv WINDOW OUT.fa [MIN_ACGT=0.8]   (samtools in PATH; WINDOWS.tsv: flank, index)
Window i of a p arm = flank bases [i*W, (i+1)*W); of a q arm = [L-(i+1)*W, L-i*W) reverse-complemented (as kmer_windows.py).
Windows past the last full window are an error. A window with < MIN_ACGT of A/C/G/T is dropped (logged).
Record name: <flank>|<i>|<i*W>."""
import sys, subprocess, datetime, tempfile, os
F, WL, W, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]; MIN = float(sys.argv[5]) if len(sys.argv) > 5 else 0.8
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(F + ".fai")}
reg = {"p": [], "q": []}; nmap = {}
for l in open(WL):
    fl, i = l.split()[:2]; i = int(i)
    if fl not in L: sys.exit(f"FATAL {fl} not in {F}.fai")
    if (i + 1) * W > L[fl]: sys.exit(f"FATAL {fl} window {i} past the flank end {L[fl]}")
    q = fl.endswith("_qarm"); s, e = (L[fl] - (i + 1) * W, L[fl] - i * W) if q else (i * W, (i + 1) * W)
    r = f"{fl}:{s + 1}-{e}"; reg["q" if q else "p"].append(r); nmap[r + ("/rc" if q else "")] = f"{fl}|{i}|{i * W}"
kept = drop = 0
with open(OUT, "w") as o:
    for side, rs in reg.items():
        if not rs: continue
        with tempfile.NamedTemporaryFile("w", delete=False, dir=os.path.dirname(os.path.abspath(OUT))) as t: t.write("\n".join(rs) + "\n")
        cmd = ["samtools", "faidx", F, "-r", t.name] + (["-i"] if side == "q" else [])  # -i appends the default "/rc" to the name
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True); nm = None; buf = []
        def emit():
            global kept, drop
            s = "".join(buf).upper()
            if (len(s) - s.count("N")) / len(s) < MIN: drop += 1; return
            o.write(f">{nmap[nm]}\n{s}\n"); kept += 1
        for l in p.stdout:
            if l[0] == ">":
                if nm: emit()
                nm, buf = l[1:].strip(), []
            else: buf.append(l.strip())
        if nm: emit()
        if p.wait(): sys.exit(f"FATAL samtools faidx failed ({side})")
        os.unlink(t.name)
log(f"{WL}: {len(nmap)} windows requested, {kept} written, {drop} dropped (< {MIN} ACGT) -> {OUT}")
