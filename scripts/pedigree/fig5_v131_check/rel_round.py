#!/usr/bin/env python3
"""v1.3.2 round 4 edits (user 2026-12-11, option 1 'prudent'): undecided_repeat_blood_not_hom candidates confirmed by the relatives.
usage: rel_round.py HAP OUT_DIR   (run in washu_v131; env BASE as round3.sh: v132_work/full or v132_work/reasm_applied)
Selected: v132_work/rel_check/HAP.tsv verdict apply_relatives with >= 1 support copy in HAP.copies.tsv whose v1.3.1 (long-read assembly)
tract length equals the ALT tract length. The v1.3.1 tract with its exact 100 bp flanks (illumina/ref/HAP.decoy.fa) must occur once in
BASE/HAP.fa (so earlier edits did not touch it, else skipped: not_found / not_unique); the VCF record of illumina/concord/HAP.rule.tsv
(REF, ALT at the anchor) is moved there and its REF checked; skipped (near_edit) if a round-2/3 edit of v132_work/round3/HAP.final.vcf.gz
lies within 150 bp of the tract.
out: OUT_DIR/HAP.rel.tsv (one row per selected candidate with base position and status), OUT_DIR/HAP.edits.vcf.gz (SRC=r4_rel, base coordinates)."""
import sys, os, csv, gzip, subprocess, collections, time
H, O = sys.argv[1:3]; os.makedirs(O, exist_ok=True); BASE = os.environ["BASE"]; F, P = 100, 150
ST = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; BG = "/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip"
BC = "/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools"
log = lambda m: print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
def seq(fa, c): return "".join(subprocess.run([ST, "faidx", fa, c], capture_output=True, text=True, check=True).stdout.split("\n")[1:]).upper()
ok = {(r["contig"], r["pos"]) for r in csv.DictReader(open(f"v132_work/rel_check/{H}.copies.tsv"), delimiter="\t")
      if r["evidence"] == "support" and r["rel_tract_len"] == r["alt_tract_len"]}
rel = [r for r in csv.DictReader(open(f"v132_work/rel_check/{H}.tsv"), delimiter="\t") if r["verdict"] == "apply_relatives"]
sel = sorted((r for r in rel if (r["contig"], r["pos"]) in ok), key=lambda r: (r["contig"], int(r["pos"])))
RU = {(r["contig"], r["pos"]): r for r in csv.DictReader(open(f"illumina/concord/{H}.rule.tsv"), delimiter="\t")}
E = collections.defaultdict(list)
for l in gzip.open(f"v132_work/round3/{H}.final.vcf.gz", "rt"):
    if l[0] != "#": x = l.split("\t"); E[x[0]].append((int(x[1]), int(x[1]) + len(x[3]) - 1))
log(f"{H}: apply_relatives {len(rel)}, with a support copy of v1.3.1 length == ALT {len(sel)}; base {BASE}; round-2/3 edits {sum(map(len, E.values()))}")
out, rec, st, c0 = [], [], collections.Counter(), None
for r in sel:
    c = r["contig"]
    if c != c0: s1, sb, c0 = seq(f"illumina/ref/{H}.decoy.fa", c), seq(f"{BASE}/{H}.fa", c), c
    j, T = int(r["pos"]), int(r["tract_len"]); u = RU[(c, r["pos"])]; key = s1[j - F:j + T + F]
    i = sb.find(key); bp = "."
    if i < 0: s = "not_found"
    elif sb.find(key, i + 1) >= 0: s = "not_unique"
    else:
        bp = i + F  # 1-based anchor = 0-based tract start
        if sb[bp - 1:bp - 1 + len(u["ref"])] != u["ref"]: log(f"ERROR {H} {c}:{r['pos']} REF mismatch at base {bp}"); sys.exit(1)
        s = "near_edit" if any(a <= bp + T + P and bp - P <= b for a, b in E[c]) else "applied"
        if s == "applied": rec.append((c, bp, u["ref"], u["alt"]))
    st[s] += 1; out.append([c, r["pos"], T, r["alt_tract_len"], u["ref"], u["alt"], bp, s])
with open(f"{O}/{H}.rel.tsv", "w") as f:
    f.write("contig\tpos_v131\ttract_len\talt_tract_len\tref\talt\tbase_pos\tstatus\n"); [f.write("\t".join(map(str, x)) + "\n") for x in out]
fai = {l.split("\t")[0]: l.split("\t")[1] for l in open(f"{BASE}/{H}.fa.fai")}
with open(f"{O}/{H}.edits.vcf", "w") as f:
    f.write('##fileformat=VCFv4.2\n##INFO=<ID=SRC,Number=1,Type=String,Description="Correction rule">\n')
    for c in sorted({x[0] for x in rec}): f.write(f"##contig=<ID={c},length={fai[c]}>\n")
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for c, p, a, b in sorted(rec): f.write(f"{c}\t{p}\t.\t{a}\t{b}\t.\tPASS\tSRC=r4_rel\n")
subprocess.run([BG, "-f", f"{O}/{H}.edits.vcf"], check=True); subprocess.run([BC, "index", "-t", f"{O}/{H}.edits.vcf.gz"], check=True)
log(f"DONE {H}: {dict(st)}")
