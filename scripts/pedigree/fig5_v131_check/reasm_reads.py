#!/usr/bin/env python3
"""Whole-genome read check of one local-reassembly candidate (user 2026-12-09: look at MAPQ and mismatches/indels, not only scores).
usage: reasm_reads.py OUT_DIR CORES SM [v132]   (after reasm_check.py; run in washu_v131 on lambda01)
v132: the base is v1.3.2 (v132_work/full/SM#1.fa + SM#2.fa) instead of v1.3.1: the piece goes in place of the v1.3.2 interval that
the v1.3.1 cut maps to (v132_work/full/HAP.chain, both ends inside ungapped blocks); output reads.v132.tsv, plus Illumina k-mers
(short/meryl/SM.k21.meryl) absent from the reads in the base interval +-1 kb, old vs new.
in OUT_DIR: window.fa (header HAP#CHR:a-b on longref = v1.3.1), check.tsv (cut_window L-R, cut_contig qL-qR, 0-based in the window), new_window.fa.
genomes: old = longref/SM.dip.fa (both haplotypes); new = the same with window[L:R] replaced by the contig piece.
reads: primary HiFi blood, ONT duplex, ONT adaptive sampling reads aligned (longmap/, all-to-all) to the window and to the same
coordinates of the sister haplotype; each set aligned with minimap2 2.28 (map-hifi / map-ont) to the whole old and new genome.
per technology and genome, primary alignments overlapping the piece: reads, MAPQ >= 20, and, counted only on the read part inside the
piece (cs tag: mismatches, inserted and deleted bases each count 1 per event): bases in the piece, differences per kb (all reads pooled),
reads with >= 1 kb in the piece and 0 differences there, reads spanning the piece with >= 1 kb on both sides.
out: OUT_DIR/reads.tsv. Old-genome indexes are kept in /scratch/guarracino/tmp/phrs/mmi/ (one per person and preset)."""
import sys, os, subprocess, statistics, tempfile, datetime, shutil
O, C, SM = sys.argv[1:4]; V = sys.argv[4] if len(sys.argv) > 4 else "v131"
ML = "/gnu/store/8zwv41mb9sgb08652jfn9s4h697550v9-meryl-1.4.1/bin/meryl-lookup"
ST = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; MM = "/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2"
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", flush=True)
sh = lambda c: subprocess.run(f"taskset -c {C} bash -c 'set -euo pipefail; {c}'", shell=True, check=True, capture_output=True, text=True).stdout
hdr = open(f"{O}/window.fa").readline()[1:].strip(); ctg, rng = hdr.rsplit(":", 1); a, b = map(int, rng.split("-"))
ck = dict(l.split() for l in open(f"{O}/check.tsv")); L, R = map(int, ck["cut_window"].split("-")); qL, qR = map(int, ck["cut_contig"].split("-"))
piece = "".join(open(f"{O}/new_window.fa").read().split("\n")[1:])[L:L + qR - qL]
hap = ctg.rsplit("#", 1)[0]; ch = ctg.rsplit("#", 1)[1]; sis = hap[:-1] + ("2" if hap.endswith("1") else "1")
T = tempfile.mkdtemp(dir="/scratch/guarracino/tmp/phrs", prefix="rreads."); MI = "/scratch/guarracino/tmp/phrs/mmi"; os.makedirs(MI, exist_ok=True)
if V == "v132":
    BF = f"{T}/base.fa"; sh(f"cat v132_work/full/{SM}#1.fa v132_work/full/{SM}#2.fa > {BF}")
    B = []
    with open(f"v132_work/full/{hap}.chain") as f:
        on = False
        for x in f:
            x = x.split()
            if not x: continue
            if x[0] == "chain": on = x[2] == ctg; t0, q0 = int(x[5]), int(x[10]); continue
            if on:
                n0 = int(x[0]); B.append((t0, t0 + n0, q0))
                if len(x) == 3: t0 += n0 + int(x[1]); q0 += n0 + int(x[2])
    def lift(p):
        for u, w, q in B:
            if u < p <= w: return q + p - u
        sys.exit(f"ERROR {p} not in an ungapped chain block")
    b0, b1 = lift(a + L), lift(a + R - 1)  # base interval, 1-based
else: BF = f"longref/{SM}.dip.fa"; b0, b1 = a + L, a + R - 1
PS = {"old": (b0, b1), "new": (b0, b0 + len(piece) - 1)}  # 1-based piece on ctg in the base and in the new genome
log(f"{O}: {ctg} piece old {PS['old'][0]:,}-{PS['old'][1]:,} ({R - L:,} bp), new {PS['new'][0]:,}-{PS['new'][1]:,} ({len(piece):,} bp)")
log(f"base {V}: {ctg} {b0:,}-{b1:,} ({b1 - b0 + 1:,} bp)")
with open(BF) as f, open(f"{T}/new.fa", "w") as g:  # new genome: splice the piece into ctg
    name, seq, n = None, [], 0
    def put():
        global n
        if name is None: return
        s = "".join(seq)
        if name == ctg:
            if V == "v131": assert s[b0 - 1:b1] == "".join(open(f"{O}/old_window.fa").read().split("\n")[1:])[L:R], "old piece differs from longref"
            for w, kk in (("old", s[b0 - 1001:b1 + 1000]), ("new", s[b0 - 1001:b0 - 1] + piece + s[b1:b1 + 1000])):
                open(f"{T}/{w}.k.fa", "w").write(f">{w}\n{kk}\n")
            s = s[:b0 - 1] + piece + s[b1:]; n += 1
        g.write(f">{name}\n"); [g.write(s[i:i + 80] + "\n") for i in range(0, len(s), 80)]
    for l in f:
        if l[0] == ">": put(); name, seq = l[1:].split()[0], []
        else: seq.append(l.strip())
    put()
assert n == 1, f"contig {ctg} replaced {n} times"
log("new genome written")
res = []
for t, px in (("hifi_blood", "map-hifi"), ("ont_duplex", "map-ont"), ("ont_as", "map-ont")):
    sh(f"{ST} view -F 0x904 -T longref/{SM}.dip.fa -b longmap/{SM}.{t}.cram \"{ctg}:{a}-{b}\" \"{sis}#{ch}:{a}-{b}\" | {ST} fastq - 2>/dev/null > {T}/{t}.fq")
    for gv in ("old", "new"):
        idx = (f"{MI}/{SM}.old.{px}.mmi" if V == "v131" else f"{MI}/{SM}.v132.{px}.mmi") if gv == "old" else f"{T}/new.{px}.mmi"
        if not os.path.exists(idx): log(f"index {idx}"); sh(f"{MM} -t 16 -x {px} -d {idx}.tmp {BF if gv == 'old' else T + '/new.fa'} 2>/dev/null && mv {idx}.tmp {idx}")
        out = sh(f"{MM} -t 16 -a --cs -x {px} {idx} {T}/{t}.fq 2>/dev/null | {ST} view -F 0x904 -")
        s, e = PS[gv]; mq = []; bp = df = z = sp = 0
        for l in out.splitlines():
            x = l.split("\t")
            if x[2] != ctg: continue
            p = int(x[3]); rl = sum(int(v) for v, o in __import__("re").findall(r"(\d+)([MDN=X])", x[5])); q = p + rl - 1
            if q < s or p > e: continue
            mq.append(int(x[4])); cs = [f[5:] for f in x[11:] if f.startswith("cs:Z:")][0]; r0 = p; b1 = d1 = 0  # walk the reference
            for op, v in __import__("re").findall(r"([:*+\-])([0-9]+|[a-z]+)", cs):
                if op == ":": n = int(v); b1 += max(0, min(r0 + n - 1, e) - max(r0, s) + 1); r0 += n
                elif op == "*": d1 += s <= r0 <= e; b1 += s <= r0 <= e; r0 += 1
                elif op == "-": n = len(v) // 1; d1 += s <= r0 <= e; b1 += max(0, min(r0 + n - 1, e) - max(r0, s) + 1); r0 += n
                elif op == "+": d1 += s <= r0 <= e
            bp += b1; df += d1; z += b1 >= 1000 and d1 == 0; sp += p <= s - 1000 and q >= e + 1000
        r = (t, gv, len(mq), sum(m >= 20 for m in mq), bp, round(1000 * df / bp, 3) if bp else "NA", z, sp)
        res.append(r); log(f"{t} {gv}: reads on piece {r[2]}, MAPQ>=20 {r[3]}, read bases in piece {r[4]:,}, differences per kb {r[5]}, reads with >=1 kb in piece and 0 differences {r[6]}, spanning +-1 kb {r[7]}")
    if os.path.exists(f"{T}/new.{px}.mmi") and px == "map-hifi": os.remove(f"{T}/new.{px}.mmi")
for w in ("old", "new"):
    sh(f"{ML} -existence -sequence {T}/{w}.k.fa -mers short/meryl/{SM}.k21.meryl -output {T}/{w}.k.txt")
    x = open(f"{T}/{w}.k.txt").read().split(); res.append(("illumina_kmers_absent", w, int(x[1]) - int(x[3]), "", "", "", "", "")); log(f"Illumina 21-mers absent from the reads, {w} +-1 kb: {int(x[1]) - int(x[3])} of {x[1]}")
with open(f"{O}/reads{'' if V == 'v131' else '.v132'}.tsv", "w") as f:
    f.write("tech\tgenome\treads_on_piece\tmapq20\tread_bases_in_piece\tdiff_per_kb_in_piece\treads_1kb_in_piece_0diff\tspanning_1kb\n"); [f.write("\t".join(map(str, r)) + "\n") for r in res]
shutil.rmtree(T); log("DONE")
