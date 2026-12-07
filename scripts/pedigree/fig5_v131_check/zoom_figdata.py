#!/usr/bin/env python3
"""Data for the zoom images of the largest v1.3.1-patch1 corrections. Aggregates and coordinates only.

usage: zoom_figdata.py PACKAGE_DIR N OUT_DIR
Cases: the N G1 changes with the most differing bases (substitutions + small_indel_bp + large_indel_bp of corrections/corrections.tsv).
Window per case: released [orig_start - pad, orig_end + pad), pad = max(5 kb, orig_bp / 4), cut at the contig ends.
blocks: the aligned blocks of chain/<SM>.hap<h>.v1.3.1_to_patch1.chain (bcftools consensus) that overlap the window, released and patch1 coordinates.
kmers: Merqury error k-mer starts (merqury/v131 for the release, the tag of scripts_tmp/g1_finals_patch1.tsv for patch1) inside the window; patch1 window = the released
window lifted through the blocks (a window end inside a changed stretch goes to the end of the block before; contig ends to contig ends). out: OUT_DIR/zoom_cases.tsv, zoom_blocks.tsv, zoom_kmers.tsv (new dir); log on stderr.
"""
import csv, gzip, os, sys
P, N, O = sys.argv[1], int(sys.argv[2]), sys.argv[3]; D = os.path.dirname(os.path.abspath(P)); os.makedirs(O, exist_ok=False)
def log(m): print(m, file=sys.stderr, flush=True)
rows = [r for r in csv.DictReader(open(f"{P}/corrections/corrections.tsv"), delimiter="\t") if r["step"] == "G1"]
cases = sorted(rows, key=lambda r: -(int(r["substitutions"]) + int(r["small_indel_bp"]) + int(r["large_indel_bp"])))[:N]
L = {r["contig"]: int(r["length"]) for r in csv.DictReader(open(f"{P}/original_contig_lengths.tsv"), delimiter="\t")}
def chain(f, c):  # aligned blocks of contig c, and its patch1 length
    bl, cur, qs = [], None, None
    for l in open(f):
        x = l.split()
        if not x: continue
        if x[0] == "chain":
            cur = x[2] == c; t, q = int(x[5]), int(x[10])
            if cur: qs = int(x[8])
            continue
        if cur:
            bl.append((t, t + int(x[0]), q, q + int(x[0]))); t += int(x[0]); q += int(x[0])
            if len(x) == 3: t += int(x[1]); q += int(x[2])
    return bl, qs
MQ = {r["sample"]: r["merqury_tag"] for r in csv.DictReader(open(f"{D}/scripts_tmp/g1_finals_patch1.tsv"), delimiter="\t")}
def km(tag, sm, h, c, a, b): return [int(l.split("\t")[1]) for l in gzip.open(f"{D}/merqury/{tag}/{sm}/{sm}_hap{h}_only.bed.gz", "rt") if l.startswith(c + "\t") and a <= int(l.split("\t")[1]) < b]
with open(f"{O}/zoom_cases.tsv", "w") as oc, open(f"{O}/zoom_blocks.tsv", "w") as ob, open(f"{O}/zoom_kmers.tsv", "w") as ok:
    oc.write("case\t" + "\t".join(cases[0].keys()) + "\twin_start\twin_end\tfin_win_start\tfin_win_end\n"); ob.write("case\trel_start\trel_end\tfin_start\tfin_end\n"); ok.write("case\tassembly\tpos\n")
    for i, r in enumerate(cases):
        sm, h, c = r["sample"], int(r["haplotype"]), r["contig"]; a, b = int(r["orig_start"]), int(r["orig_end"]); pad = max(5000, (b - a) // 4)
        ws, we = max(0, a - pad), min(L[c], b + pad); al, qs = chain(f"{P}/chain/{sm}.hap{h}.v1.3.1_to_patch1.chain", c); bl = [x for x in al if x[1] > ws and x[0] < we]
        def lift(p):  # inside a block: exact; contig start or end: patch1 start or end; inside a changed stretch: end of the block before
            if p == 0: return 0
            if p == L[c]: return qs
            return next((q0 + p - t0 for t0, t1, q0, q1 in al if t0 <= p <= t1), None) or max(q1 for t0, t1, q0, q1 in al if t1 <= p)
        fs, fe = lift(ws), lift(we)
        oc.write(f"{i}\t" + "\t".join(r.values()) + f"\t{ws}\t{we}\t{fs}\t{fe}\n")
        for t0, t1, q0, q1 in bl: ob.write(f"{i}\t{t0}\t{t1}\t{q0}\t{q1}\n")
        kr, kf = km("v131", sm, h, c, ws, we), km(MQ[sm], sm, h, c, fs, fe)
        ok.writelines(f"{i}\treleased\t{p}\n" for p in kr); ok.writelines(f"{i}\tpatch1\t{p}\n" for p in kf)
        log(f"case {i}: {r['change_id']} {c}:{a}-{b} window {ws}-{we} -> patch1 {fs}-{fe}; {len(bl)} blocks; error k-mers {len(kr)} -> {len(kf)}")
