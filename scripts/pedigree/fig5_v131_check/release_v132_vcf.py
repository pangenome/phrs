#!/usr/bin/env python3
"""v1.3.1 -> v1.3.2 VCF and chain of one haplotype for the release, checked against the final FASTA.
usage: release_v132_vcf.py HAP OUT_DIR   (run in washu_v131; lambda01)
Records, all on v1.3.1 coordinates (REF = v1.3.1 sequence, 1-based POS), INFO SRC = rule source:
  every applied edit of v132_work/full/HAP.edits.vcf.gz (patch1, rule_repeat, rule_long, multi, het_phased, long_both) except those inside an
  accepted reassembly piece; one record per piece of v132_work/reasm_applied/HAP.fa.report.tsv (REF = the base before the piece + the v1.3.1
  interval, ALT = that base + the piece, SRC=reassembly); every round-2, -3 and -4 edit of v132_work/round4/HAP.final.vcf.gz moved to v1.3.1
  (base -> v1.3.2 around the pieces -> v1.3.1 through v132_work/full/HAP.chain; the REF must equal v1.3.1 there); an edit inside a piece
  is applied to the piece sequence of its record instead (REF checked against the piece), and an edit inside bases inserted by an earlier
  full-build edit, overlapping one, or without an identical v1.3.1 copy is merged with the full-build edits it touches into one record (REF
  = v1.3.1 span, ALT = v1.3.2 span with the round-2/3/4 edits applied; no record when ALT = REF).
Check: bcftools consensus of the v1.3.1 contigs (illumina/ref/HAP.decoy.fa, own contigs) with this VCF must equal the final FASTA
(v132_work/round4/HAP.fa), every contig; the chain of that consensus is the release chain. Exit 1 otherwise.
out: OUT_DIR/HAP.v1.3.1_to_v1.3.2.vcf.gz (+.csi), OUT_DIR/HAP.v1.3.1_to_v1.3.2.chain, log on stderr."""
import sys, os, gzip, subprocess, collections, datetime
H, O = sys.argv[1:3]; os.makedirs(O, exist_ok=True)
ST = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; BC = "/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools"
BG = "/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip"
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
def fasta(p):
    s, c = {}, None
    for l in open(p):
        if l[0] == ">": c = l[1:].split()[0]; s[c] = []
        else: s[c].append(l.strip())
    return {k: "".join(v).upper() for k, v in s.items()}
FD = os.environ.get("FINAL_DIR", "v132_work/round4"); FIN = f"{FD}/{H}.fa";  # FINAL_DIR=v132_work/round5: with the 2026-12-16 site fix
V1 = f"v132_work/short/{H}.v131.own.fa"; S1 = fasta(V1); log(f"{H}: v1.3.1 own contigs {len(S1)} from {V1}, final {FIN}")
PC = collections.defaultdict(list); rp = f"v132_work/reasm_applied/{H}.fa.report.tsv"; acc = {}
if os.path.exists(rp):
    for l in list(open(rp))[1:]: x = l.rstrip("\n").split("\t"); PC[x[0]].append((int(x[3]), int(x[4]), int(x[6]), int(x[1]), int(x[2])))
    RA = fasta(f"v132_work/reasm_applied/{H}.fa")
def b2v(c, p):
    sh = 0
    for a, b, L, *_ in sorted(PC[c]):
        if p < a + sh: break
        if p < a + sh + L: return None
        sh += L - (b - a + 1)
    return p - sh
CB = collections.defaultdict(list); cc = None
for x in open(f"v132_work/full/{H}.chain"):
    x = x.split()
    if not x: continue
    if x[0] == "chain": cc = x[2]; t, q = int(x[5]), int(x[10]); continue
    n = int(x[0]); CB[cc].append((t, q, n))
    if len(x) == 3: t += n + int(x[1]); q += n + int(x[2])
def to131(c, p):
    for t, q, n in CB[c]:
        if q < p <= q + n: return t + p - q
    return None
R = []; cnt = collections.Counter(); FR = collections.defaultdict(list); sh2 = collections.Counter()
for l in gzip.open(f"v132_work/full/{H}.edits.vcf.gz", "rt"):  # sorted by contig and position
    if l[0] == "#": continue
    x = l.rstrip("\n").split("\t"); c, p, r, a, src = x[0], int(x[1]), x[3], x[4], x[7].split("SRC=")[1]
    v0 = p + sh2[c]; sh2[c] += len(a) - len(r)  # v1.3.2 start of this edit
    if any(s1 <= p <= e1 for *_, s1, e1 in PC[c]): cnt["replaced_by_reassembly"] += 1; continue
    e = [c, p, r, a, src]; R.append(e); FR[c].append((v0, v0 + len(a) - 1, e)); cnt[src] += 1
PB = {c: [(a2 + sum(LL - (bb - aa + 1) for aa, bb, LL, *_ in v if bb < a2), L) for a2, b2, L, *_ in v] for c, v in PC.items()}  # piece start on the base, length
IN = collections.defaultdict(list); E3 = collections.defaultdict(list); S2 = None
for l in gzip.open(f"{FD}/{H}.final.vcf.gz", "rt"):
    if l[0] == "#": continue
    x = l.rstrip("\n").split("\t"); c, p, r, a, src = x[0], int(x[1]), x[3], x[4], x[7].split("SRC=")[1]; v2 = b2v(c, p)
    if v2 is None or any(p == b0 - 1 and len(r) > 1 for b0, L in PB.get(c, [])):  # inside a piece, or anchored on the base before it and reaching into it (2026-12-13)
        IN[c].append((p, r, a, src)); cnt[f"{src.split('_')[0]}_inside_piece"] += 1; continue
    E3[c].append((v2, v2 + len(r) - 1, r, a, src))
hit = lambda u1, u2, L: [x for x in L if x[0] <= u2 and u1 <= x[1]]
for c, L3 in E3.items():  # an edit whose v1.3.2 span touches an earlier (full-build) edit, or has no clean v1.3.1 copy, is merged with it
    done = set()
    for k, (v2, ve, r, a, src) in enumerate(sorted(L3)):
        if k in done: continue
        p1 = to131(c, v2)
        if not hit(v2, ve, FR[c]) and p1 is not None and to131(c, ve) == p1 + len(r) - 1 and S1[c][p1 - 1:p1 - 1 + len(r)] == r.upper():
            R.append((c, p1, r, a, src)); cnt[src.split("_")[0]] += 1; done.add(k); continue
        u1, u2, cl3, clf = v2, ve, {k}, []
        while True:  # cluster: earlier edits and round-2/3/4 edits overlapping the union, until stable
            f2 = hit(u1, u2, FR[c]); k2 = {j for j, y in enumerate(sorted(L3)) if y[0] <= u2 and u1 <= y[1]}
            n1, n2 = min([u1] + [x[0] for x in f2] + [sorted(L3)[j][0] for j in k2]), max([u2] + [x[1] for x in f2] + [sorted(L3)[j][1] for j in k2])
            if (n1, n2) == (u1, u2) and len(f2) == len(clf) and k2 == cl3: break
            u1, u2, clf, cl3 = n1, n2, f2, k2
        P1 = next((x[2][1] for x in clf if x[0] == u1), None) or to131(c, u1)
        P2 = next((x[2][1] + len(x[2][2]) - 1 for x in clf if x[1] == u2), None) or to131(c, u2)
        if P1 is None or P2 is None: log(f"ERROR cluster {c}:{u1}-{u2} (v1.3.2) has no v1.3.1 ends"); sys.exit(1)
        if S2 is None: S2 = fasta(f"v132_work/full/{H}.fa")
        alt = S2[c][u1 - 1:u2]
        for j in sorted(cl3, reverse=True):
            y = sorted(L3)[j]; o = y[0] - u1
            if alt[o:o + len(y[2])] != y[2].upper(): log(f"ERROR round-2/3/4 edit {c}:{y[0]} REF differs from v1.3.2"); sys.exit(1)
            alt = alt[:o] + y[3].upper() + alt[o + len(y[2]):]
        for x in clf: R.remove(x[2]); FR[c].remove(x)
        ref = S1[c][P1 - 1:P2]; srcs = "+".join([x[2][4] for x in clf] + [sorted(L3)[j][4] for j in sorted(cl3)]); done |= cl3
        if alt == ref: cnt["merged_back_to_v131"] += 1; log(f"{c}:{P1}-{P2} v1.3.1 restored by {srcs}"); continue
        if alt[0] != ref[0]:  # VCF needs an anchor base for an indel when the first bases differ: take the base before
            P1 -= 1; ref = S1[c][P1 - 1] + ref; alt = S1[c][P1 - 1] + alt
        R.append((c, P1, ref, alt, srcs)); cnt["merged"] += 1; log(f"{c}:{P1} {len(ref)} -> {len(alt)} bp merged record {srcs}")
for c, v in PC.items():
    for a2, b2, L, s1, e1 in v:
        pos = sum(LL - (bb - aa + 1) for aa, bb, LL, *_ in v if bb < a2)  # earlier pieces on the contig shift the base
        b0 = a2 + pos; piece = RA[c][b0 - 2:b0 - 1 + L]  # the base before the piece (the record's anchor) + the piece
        if piece[0] != S1[c][s1 - 2].upper(): log(f"ERROR {c}: base before the piece differs from v1.3.1 {s1 - 1}"); sys.exit(1)
        for p, r, a, src in sorted((e for e in IN[c] if b0 - 1 <= e[0] < b0 + L), reverse=True):  # edits inside the piece or on its anchor, last first
            o = p - b0 + 1
            if o + len(r) > L + 1 or piece[o:o + len(r)] != r.upper(): log(f"ERROR edit {c}:{p} ({len(r)} -> {len(a)} bp) does not fit its piece"); sys.exit(1)
            piece = piece[:o] + a.upper() + piece[o + len(r):]
        R.append((c, s1 - 1, S1[c][s1 - 2:e1], piece, "reassembly")); cnt["reassembly"] += 1
R.sort(key=lambda e: (e[0], e[1]))
bad = [e for e in R if S1[e[0]][e[1] - 1:e[1] - 1 + len(e[2])] != e[2].upper()]
if bad: log(f"ERROR {len(bad)} records whose REF differs from v1.3.1, first at {[(e[0], e[1], e[4]) for e in bad[:2]]}"); sys.exit(1)
ov = [(R[i - 1], R[i]) for i in range(1, len(R)) if R[i][0] == R[i - 1][0] and R[i][1] <= R[i - 1][1] + len(R[i - 1][2]) - 1]
if ov: log(f"ERROR {len(ov)} overlapping records, first at {ov[0][0][0]}:{ov[0][0][1]} and {ov[0][1][1]} ({ov[0][0][4]}, {ov[0][1][4]})"); sys.exit(1)
T = f"{O}/{H}.v1.3.1_to_v1.3.2"; L1 = {k: len(v) for k, v in S1.items()}
with open(T + ".vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n##source=release_v132_vcf.py (v1.3.1 -> v1.3.2)\n"
            "##INFO=<ID=SRC,Number=1,Type=String,Description=\"kind of change (local_reassembly = region reassembled from long reads, README)\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
    for c in S1: f.write(f"##contig=<ID={c},length={L1[c]}>\n")
    f.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{H.split('#')[0]}\n")
    lab = lambda s: "+".join({"patch1": "local_reassembly", "r5_site": "site_check"}.get(t, t) for t in s.split("+"))
    for c, p, r, a, s in R: f.write(f"{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\tSRC={lab(s)}\tGT\t1\n")
subprocess.run([BG, "-f", T + ".vcf"], check=True); subprocess.run([BC, "index", "-c", T + ".vcf.gz"], check=True)
subprocess.run([BC, "consensus", "-f", V1, "-c", T + ".chain", "-o", T + ".check.fa", T + ".vcf.gz"], check=True)
A, B = fasta(T + ".check.fa"), fasta(FIN); diff = [c for c in B if A.get(c) != B[c]] + [c for c in A if c not in B]
os.remove(T + ".check.fa")
if diff: log(f"ERROR consensus differs from {FIN} on {diff}"); sys.exit(1)
log(f"{H}: {len(R):,} records {dict(cnt)}; bcftools consensus of v1.3.1 = {FIN} on all {len(B)} contigs; wrote {T}.vcf.gz, {T}.chain")
