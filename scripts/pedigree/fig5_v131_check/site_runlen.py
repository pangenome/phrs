#!/usr/bin/env python3
"""Homopolymer run length, read by read, at one site of a v1.3.2 haplotype (to check a 1 bp repeat length after the release).
usage: site_runlen.py D SAMPLE HAP CHROM POS132 SAMTOOLS
Finds the homopolymer run that contains or starts nearest to POS132 (1-based) in release_v1.3.2, takes the 12 bp before and after it,
maps POS132 to v1.3.1 with release_v1.3.2/changes/changes.tsv (sum of length changes before it), checks the same flanked run in v1.3.1
and in the other haplotype (v1.3.1, within +-50 kb of the same position), then counts the run length in every primary read (MAPQ >= 0 and >= 1)
that holds both exact flanks: short reads all-to-one on this haplotype (illumina/cram/SAMPLE#HAP.{element_cell,illumina_cell,illumina_blood}.cram)
and long reads on the diploid v1.3.1 (longmap/SAMPLE.{hifi_blood,ont_duplex}.cram, region on this haplotype and on the other).
Reads: the run lengths of every flanked copy in a read, in read order, counted per pattern (the flanked run can be a tandem copy).
Prints only lengths and counts, never sequence. Log on stderr.
"""
import collections, csv, re, subprocess, sys, time
D, S, H, C, P, ST = sys.argv[1:7]; P = int(P); A = 12; O = "2" if H == "1" else "1"
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
def fa(path, ctg, a, b):
    out = subprocess.run([ST, "faidx", path, f"{ctg}:{a}-{b}"], capture_output=True, text=True, check=True).stdout
    return "".join(out.split("\n")[1:]).upper()
log(f"inputs D {D} sample {S} hap {H} chrom {C} pos132 {P} samtools {ST}")
ctg = f"{S}#{H}#{C}"; W = 60; s = fa(f"{D}/release_v1.3.2/assemblies/{S}#{H}.fa.gz", ctg, P - W, P + W); i = W
runs = [(m.start(), m.end()) for m in re.finditer(r"A+|C+|G+|T+", s)]
st, en = min(runs, key=lambda r: 0 if r[0] <= i < r[1] else min(abs(r[0] - i), abs(r[1] - 1 - i)))
b = s[st]; n132 = en - st; L, R = s[st - A:st], s[en:en + A]; run132 = P - W + st
log(f"v1.3.2 run: base {b} length {n132} at {ctg}:{run132} (1-based first base), {abs(run132 - P)} bp from POS132")
if L.endswith(b) or R.startswith(b): sys.exit("ERROR flank continues the run")
off = 0
for r in csv.DictReader(open(f"{D}/release_v1.3.2/changes/changes.tsv"), delimiter="\t"):
    if r["contig"] == ctg and r["status"] == "applied" and r["v132_start"] != "." and int(r["v132_end"]) < run132: off += int(r["length_change"])
p131 = run132 - off; log(f"length change of applied changes before the run on {ctg}: {off} bp -> v1.3.1 position about {p131}")
pat = re.compile(re.escape(L) + f"({b}*)" + re.escape(R))
def asm_len(path, c, a, z):
    t = fa(path, c, max(1, a), z); h = [(m.start() + max(1, a), len(m.group(1))) for m in pat.finditer(t)]
    return h
for lab, path, c, a, z in (("v1.3.2 same hap", f"{D}/release_v1.3.2/assemblies/{S}#{H}.fa.gz", ctg, run132 - 2000, run132 + 2000), ("v1.3.1 same hap", f"{D}/norm_v131/{S}#{H}.fa.gz", ctg, p131 - 2000, p131 + 2000),
                           ("v1.3.1 other hap", f"{D}/norm_v131/{S}#{O}.fa.gz", f"{S}#{O}#{C}", p131 - 50000, p131 + 50000),
                           ("v1.3.2 other hap", f"{D}/release_v1.3.2/assemblies/{S}#{O}.fa.gz", f"{S}#{O}#{C}", p131 - 50000, p131 + 50000)):
    h = asm_len(path, c, a, z); log(f"{lab}: {len(h)} flanked runs in {c}:{max(1,a)}-{z}: " + ", ".join(f"pos {x} length {y}" for x, y in h))
def reads(cram, ref, c, a, z):
    v = subprocess.run([ST, "view", "-F", "0x904", "-T", ref, cram, f"{c}:{a}-{z}"], capture_output=True, text=True, check=True).stdout
    # one key per read: the lengths of every flanked run in the read, in read order (tandem copies of the flanked run)
    q0, q1, nf = collections.Counter(), collections.Counter(), 0
    for l in v.splitlines():
        f = l.split("\t", 10); k = ",".join(str(len(m.group(1))) for m in pat.finditer(f[9]))
        if not k: nf += 1; continue
        q0[k] += 1
        if int(f[4]) >= 1: q1[k] += 1
    return q0, q1, nf
fmt = lambda c: " ".join(f"[{k}] x{c[k]}" for k in sorted(c)) or "none"
for src in ("element_cell", "illumina_cell", "illumina_blood"):
    q0, q1, nf = reads(f"{D}/illumina/cram/{S}#{H}.{src}.cram", f"{D}/illumina/ref/{S}#{H}.decoy.fa", ctg, p131 - 600, p131 + 600)
    log(f"short {src} all-to-one {S}#{H}: lengths (count) MAPQ>=0 {fmt(q0)} | MAPQ>=1 {fmt(q1)} | reads without both flanks {nf}")
for src in ("hifi_blood", "ont_duplex"):
    for c in (ctg, f"{S}#{O}#{C}"):
        h = asm_len(f"{D}/norm_v131/{S}#{c.split('#')[1]}.fa.gz", c, p131 - 50000, p131 + 50000)
        if not h: log(f"long {src} {c}: no flanked run in v1.3.1, skipped"); continue
        x, y = h[0][0], h[-1][0]; q0, q1, nf = reads(f"{D}/longmap/{S}.{src}.cram", f"{D}/longref/{S}.dip.fa", c, x - 5, y + n132 + 5)
        log(f"long {src} on {c}:{x}-{y} ({len(h)} copies): lengths (count) MAPQ>=0 {fmt(q0)} | MAPQ>=1 {fmt(q1)} | reads without both flanks {nf}")
log("DONE")
