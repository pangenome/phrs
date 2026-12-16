#!/usr/bin/env python3
"""One 1 bp homopolymer deletion on a v1.3.2 haplotype (user 2026-12-16: correct PAN028#2 chr18, T5 -> T4 at copy 14 of an 18-copy 44 bp
unit, where ONT duplex 9 of 9 reads, 45 of 45 short reads, the mother's and the grandfather's copies carry T4).
usage: fix_site.py HAP CHROM POS LENGTH OUT_DIR   (run in washu_v131; POS = 1-based first base of the run in v132_work/round4/HAP.fa,
LENGTH = its current length; the run loses one base)
in: v132_work/round4/HAP.fa (v1.3.2), v132_work/round4/HAP.final.vcf.gz (round-2/3/4 edits on the base), the base = v132_work/reasm_applied/HAP.fa
(or v132_work/full/HAP.fa when the haplotype has no reassembly piece).
The run is found in the base by its 60 bp flanks on both sides (exactly one hit required); the edit is written on the base (anchor base + run
base -> anchor base, SRC=r5_site) and added to the round-4 edits (no other edit within 10 bp allowed).
out: OUT_DIR/HAP.final.vcf.gz (+.tbi) and OUT_DIR/HAP.fa (+.fai, same line width as round 4). Check: bcftools consensus of the base with the
new VCF equals the new FASTA on every contig, and consensus of the base with the round-4 VCF equals round 4 (method check). Log on stderr."""
import sys, os, re, gzip, hashlib, subprocess, datetime
H, C, P, N, O = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]; os.makedirs(O, exist_ok=True); ctg = f"{H}#{C}"
BC = "/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools"; ST = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"
BG = "/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin"
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
def fasta(p):
    s, c = {}, None
    for l in open(p):
        if l[0] == ">": c = l[1:].split()[0]; s[c] = []
        else: s[c].append(l.strip())
    return {k: "".join(v) for k, v in s.items()}
def md5s(d): return {k: hashlib.md5(v.upper().encode()).hexdigest() for k, v in d.items()}
R4, V4 = f"v132_work/round4/{H}.fa", f"v132_work/round4/{H}.final.vcf.gz"
BASE = f"v132_work/reasm_applied/{H}.fa" if os.path.exists(f"v132_work/reasm_applied/{H}.fa") else f"v132_work/full/{H}.fa"
log(f"inputs: hap {H} contig {ctg} run start {P} length {N}, v1.3.2 {R4}, round-4 edits {V4}, base {BASE}, out {O}")
F = fasta(R4); s = F[ctg]; i = P - 1; b = s[i].upper()
if s[i:i + N].upper() != b * N or s[i - 1].upper() == b or s[i + N].upper() == b: sys.exit(f"ERROR {ctg}:{P} is not a run of {N} x {b}")
ctx = (s[i - 60:i] + s[i:i + N] + s[i + N:i + N + 60]).upper(); log(f"v1.3.2 run: {N} x {b} at {ctg}:{P}, context 60 + {N} + 60 bp")
B = fasta(BASE); hits = [m.start() for m in re.finditer(f"(?={re.escape(ctx)})", B[ctg].upper())]
if len(hits) != 1: sys.exit(f"ERROR context found {len(hits)} times in the base {ctg}")
bp = hits[0] + 60 + 1; log(f"base run start {bp} (1-based), base and v1.3.2 differ by {P - bp} bp here (round-2/3/4 edits before it)")
anc = B[ctg][bp - 2].upper(); rec = (ctg, bp - 1, anc + b, anc, "r5_site")
hdr, recs = [], []
for l in gzip.open(V4, "rt"):
    if l[0] == "#": hdr.append(l); continue
    x = l.rstrip("\n").split("\t"); recs.append(x)
near = [x for x in recs if x[0] == ctg and abs(int(x[1]) - rec[1]) <= 10 + len(x[3])]
if near: sys.exit(f"ERROR round-4 edit within 10 bp: {[(x[0], x[1]) for x in near]}")
tmpl = recs[0]; new = [ctg, str(rec[1]), ".", rec[2], rec[3]] + tmpl[5:7] + [f"SRC={rec[4]}"] + tmpl[8:]
recs.append(new); order = {c: k for k, c in enumerate(l.split("ID=")[1].split(",")[0] for l in hdr if l.startswith("##contig"))}
recs.sort(key=lambda x: (order[x[0]], int(x[1]))); V5 = f"{O}/{H}.final.vcf"
with open(V5, "w") as f: f.write("".join(hdr)); [f.write("\t".join(x) + "\n") for x in recs]
subprocess.run(f"{BG}/bgzip -f {V5} && {BG}/tabix -f -p vcf {V5}.gz", shell=True, check=True); log(f"round-4 records {len(recs) - 1} + 1 -> {V5}.gz")
F[ctg] = s[:i] + s[i + 1:]; W = int(open(R4 + ".fai").readline().split("\t")[3]); FA = f"{O}/{H}.fa"
with open(FA, "w") as f:
    for c, v in F.items(): f.write(f">{c}\n" + "".join(v[k:k + W] + "\n" for k in range(0, len(v), W)))
subprocess.run([ST, "faidx", FA], check=True); log(f"new FASTA {FA}: {ctg} {len(s)} -> {len(F[ctg])} bp, line width {W}")
def cons(v, out):
    with open(out, "w") as f: subprocess.run([BC, "consensus", "-f", BASE, v], stdout=f, stderr=subprocess.DEVNULL, check=True)
    return md5s(fasta(out))
m4 = cons(V4, f"{O}/{H}.cons4.fa"); m5 = cons(V5 + ".gz", f"{O}/{H}.cons5.fa"); os.remove(f"{O}/{H}.cons4.fa"); os.remove(f"{O}/{H}.cons5.fa")
r4, r5 = md5s(fasta(R4)), md5s(F)
if m4 != r4: sys.exit("ERROR method check: consensus of base + round-4 VCF differs from round 4")
if m5 != r5: sys.exit(f"ERROR consensus of base + new VCF differs from the new FASTA on {[c for c in r5 if m5.get(c) != r5[c]]}")
diff = [c for c in r5 if r5[c] != r4[c]]; log(f"checks passed: consensus = FASTA on all {len(r5)} contigs (round 4 and new); contigs changed: {diff}")
log("DONE")
