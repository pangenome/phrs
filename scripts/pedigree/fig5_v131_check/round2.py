#!/usr/bin/env python3
"""v1.3.2 second round (user 2026-12-09): the same short-read rule on the candidates left in v1.3.2, using the long reads already aligned to
v1.3.1 (no new long-read alignment). Two modes:
  lift HAP OUT_DIR: illumina_v132/concord/HAP.blood.tsv (v1.3.2) -> OUT_DIR/HAP.blood131.tsv in v1.3.1 coordinates through
       v132_work/full/HAP.chain; a row is kept only if REF +- 30 bp is identical in v1.3.1 and v1.3.2 (sequence unchanged there).
  edits HAP OUT_DIR: OUT_DIR/HAP.rule.tsv (short_rule.py on the lifted rows) decisions correct_* -> v1.3.2 coordinates -> paralog guard
       (Element v1.3.2 CRAM MAPQ>=20 bases < 0.9 x all in edit +- 50 bp = dup; a dup correct_repeat edit needs long_class long_hom from
       HiFi or ONT) -> OUT_DIR/HAP.edits.vcf.gz (SRC=r2_repeat / r2_long).
Env (PAN028#2 on the version with the reassembly pieces): BASE = dir of the base HAP.fa (default v132_work/full), ILLDIR = short-read dir
(default illumina_v132: concord/HAP.blood.tsv, cram, ref), PIECES = apply_reasm.py report (contig, v132_start, v132_end, piece_len; base =
v1.3.2 with these pieces): positions inside a piece are dropped, positions after it are shifted by piece_len - v1.3.2 length.
"""
import sys, csv, gzip, subprocess, collections, time, os
M, H, O = sys.argv[1:4]; SM = H.split("#")[0]
ST = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; BG = "/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip"
BC = "/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools"
BASE, ILL = os.environ.get("BASE", "v132_work/full"), os.environ.get("ILLDIR", "illumina_v132"); PC = collections.defaultdict(list)
if os.environ.get("PIECES"):
    for r in csv.DictReader(open(os.environ["PIECES"]), delimiter="\t"): PC[r["contig"]].append((int(r["v132_start"]), int(r["v132_end"]), int(r["piece_len"])))
def b2v(c, p):  # base -> v1.3.2 (1-based), None inside a piece
    sh = 0
    for s, e, L in sorted(PC[c]):
        if p < s + sh: break
        if p < s + sh + L: return None
        sh += L - (e - s + 1)
    return p - sh
def v2b(c, p):
    sh = 0
    for s, e, L in sorted(PC[c]):
        if p < s: break
        if p <= e: return None
        sh += L - (e - s + 1)
    return p + sh
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
def fetch(fa, c, s, e): return subprocess.run([ST, "faidx", fa, f"{c}:{s}-{e}"], capture_output=True, text=True, check=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
B = collections.defaultdict(list); c = None
for x in open(f"v132_work/full/{H}.chain"):
    x = x.split()
    if not x: continue
    if x[0] == "chain": c = x[2]; t, q = int(x[5]), int(x[10]); continue
    n = int(x[0]); B[c].append((t, t + n, q, q + n))
    if len(x) == 3: t += n + int(x[1]); q += n + int(x[2])
def to131(c, p):  # 1-based v1.3.2 -> v1.3.1, None in a gap
    for a, b, qa, qb in B[c]:
        if qa < p <= qb: return a + p - qa
    return None
def to132(c, p):
    for a, b, qa, qb in B[c]:
        if a < p <= b: return qa + p - a
    return None
os.makedirs(O, exist_ok=True)
if M == "lift":
    rows = list(csv.DictReader(open(f"{ILL}/concord/{H}.blood.tsv"), delimiter="\t")); keep = []; cnt = collections.Counter()
    F131, F132 = f"illumina/ref/{H}.decoy.fa", f"{BASE}/{H}.fa"
    for r in rows:
        pb = int(r["pos"]); L = len(r["ref"]); p2 = b2v(r["contig"], pb)
        if p2 is None or b2v(r["contig"], pb + L - 1) != p2 + L - 1: cnt["in_reassembly_piece"] += 1; continue
        p1 = to131(r["contig"], p2)
        if p1 is None or to131(r["contig"], p2 + L - 1) != p1 + L - 1: cnt["in_chain_gap"] += 1; continue
        if fetch(F131, r["contig"], p1 - 30, p1 + L + 29) != fetch(F132, r["contig"], pb - 30, pb + L + 29): cnt["sequence_changed_nearby"] += 1; continue
        r["pos"] = str(p1); keep.append(r); cnt["kept"] += 1
    with open(f"{O}/{H}.blood131.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(keep)
    log(f"{H}: {len(rows):,} v1.3.2 candidates -> {dict(cnt)}")
else:
    R = [r for r in csv.DictReader(open(f"{O}/{H}.rule.tsv"), delimiter="\t") if r["decision"].startswith("correct_")]
    E = []
    for r in R:
        p2 = to132(r["contig"], int(r["pos"])); p2 = None if p2 is None else v2b(r["contig"], p2)
        if p2 is None: log(f"ERROR no v1.3.2 position for {r['contig']}:{r['pos']}"); sys.exit(1)
        E.append((r["contig"], p2, r["ref"], r["alt"], r["decision"][8:], r["long_class_used"]))
    bed = f"{O}/{H}.e.bed"
    with open(bed, "w") as f: [f.write(f"{e[0]}\t{max(0, e[1] - 51)}\t{e[1] - 1 + len(e[2]) + 50}\n") for e in E]
    cr, ref = f"{ILL}/cram/{H}.element_cell.cram", f"{ILL}/ref/{H}.decoy.fa"
    q = {Q: [int(l.split("\t")[3]) for l in subprocess.run([ST, "bedcov", "-Q", str(Q), "-j", "--reference", ref, bed, cr], capture_output=True, text=True, check=True).stdout.splitlines()] for Q in (0, 20)}
    if not (len(q[0]) == len(q[20]) == len(E)): log("ERROR bedcov row count"); sys.exit(1)
    cnt = collections.Counter(); K = []
    for e, a, b in zip(E, q[0], q[20]):
        dup = b < 0.9 * a; ok = (not dup) or e[5].endswith("long_hom"); cnt[(e[4], "dup" if dup else "unique", "kept" if ok else "dropped")] += 1
        if ok: K.append(e)
    S = f"{BASE}/{H}.fa"; L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(S + ".fai")}
    bad = [e for e in K if fetch(S, e[0], e[1], e[1] + len(e[2]) - 1) != e[2].upper()]
    if bad: log(f"ERROR {len(bad)} edits whose REF differs from v1.3.2, first {bad[:3]}"); sys.exit(1)
    v = f"{O}/{H}.edits.vcf"
    with open(v, "w") as f:
        f.write("##fileformat=VCFv4.2\n##INFO=<ID=SRC,Number=1,Type=String,Description=\"Correction rule\">\n")
        for c in sorted({e[0] for e in K}): f.write(f"##contig=<ID={c},length={L[c]}>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for e in sorted(K, key=lambda e: (e[0], e[1])): f.write(f"{e[0]}\t{e[1]}\t.\t{e[2]}\t{e[3]}\t.\tPASS\tSRC=r2_{e[4]}\n")
    subprocess.run([BG, "-f", v], check=True); subprocess.run([BC, "index", "-t", v + ".gz"], check=True)
    log(f"{H}: correct_* {len(E)}; paralog guard {dict(cnt)}; edits written {len(K)}")
