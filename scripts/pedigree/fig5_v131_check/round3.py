#!/usr/bin/env python3
"""v1.3.2 third round (user 2026-12-10: iterate until nothing correctable is left): the short-read candidates that round 2 could not lift
to v1.3.1 (REF +- 30 bp changed by an earlier edit, chain gap, inside a reassembly piece), so no long-read check was possible there.
Long reads are re-aligned locally to the base sequence (the round-2 base: v1.3.2, or v1.3.2 with the reassembly pieces), then the
same rule as round 2 runs (hifi_check HiFi blood -> ONT duplex for long_low -> short_rule -> paralog guard).
  prep HAP OUT_DIR: candidates (ILLDIR/concord/HAP.blood.tsv rows dropped by round2.py lift, minus those overlapping a round-2 edit of
       v132_work/round2/HAP.final.vcf.gz), windows = candidate +- 30 kb on the base (merged) -> OUT_DIR/HAP.windows.fa and
       OUT_DIR/HAP.cand.tsv (window coordinates). Reads: primary records (-F 0x900) of longmap/SM.{hifi_blood,ont_duplex}.cram over the
       v1.3.1 interval of each window (window ends lifted through v132_work/full/HAP.chain, ends inside a piece or chain gap moved
       outward to the nearest lifted base) -> winnowmap 2.03 (-ax map-pb / map-ont -Y -L --eqx, as longmap) to the windows; each record
       keeps min(local MAPQ, genome-wide MAPQ) -> OUT_DIR/HAP.{hifi_blood,ont_duplex}.bam.
  edits HAP OUT_DIR: OUT_DIR/HAP.rule.tsv correct_* -> base coordinates -> paralog guard as round2.py (Element MAPQ, base CRAM) -> REF
       check against the base -> OUT_DIR/HAP.edits.vcf.gz (SRC=r3_repeat / r3_long).
Env BASE, ILLDIR, PIECES as round2.py."""
import sys, os, csv, gzip, subprocess, collections, time
M, H, O = sys.argv[1:4]; SM = H.split("#")[0]; os.makedirs(O, exist_ok=True)
ST = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"; BG = "/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip"
BC = "/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools"; D = os.getcwd()
WM = f"apptainer exec -B /moosefs,/scratch {D}/containers/winnowmap_2.03.sif winnowmap"; PAD = 30000; CORES = os.environ.get("CORES", "176-191")
BASE, ILL = os.environ.get("BASE", "v132_work/full"), os.environ.get("ILLDIR", "illumina_v132"); PC = collections.defaultdict(list)
if os.environ.get("PIECES"):
    for r in csv.DictReader(open(os.environ["PIECES"]), delimiter="\t"):
        PC[r["contig"]].append((int(r["v132_start"]), int(r["v132_end"]), int(r["piece_len"]), int(r["v131_start"]), int(r["v131_end"])))
log = lambda m: print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
sh = lambda c: subprocess.run(["bash", "-c", "set -euo pipefail; " + c], check=True, capture_output=True, text=True).stdout
def b2v(c, p):  # base -> v1.3.2 (1-based); inside a piece: (None, piece)
    s_ = 0
    for s, e, L, a, b in sorted(PC[c]):
        if p < s + s_: break
        if p < s + s_ + L: return None, (s, e, L, a, b)
        s_ += L - (e - s + 1)
    return p - s_, None
B = collections.defaultdict(list); c = None
for x in open(f"v132_work/full/{H}.chain"):
    x = x.split()
    if not x: continue
    if x[0] == "chain": c = x[2]; t, q = int(x[5]), int(x[10]); continue
    n = int(x[0]); B[c].append((t, t + n, q, q + n))
    if len(x) == 3: t += n + int(x[1]); q += n + int(x[2])
def to131(c, p):
    for a, b, qa, qb in B[c]:
        if qa < p <= qb: return a + p - qa
    return None
def to132(c, p):
    for a, b, qa, qb in B[c]:
        if a < p <= b: return qa + p - a
    return None
def v2b(c, p):
    s_ = 0
    for s, e, L, a, b in sorted(PC[c]):
        if p < s: break
        if p <= e: return None
        s_ += L - (e - s + 1)
    return p + s_
def end131(c, p, step):  # v1.3.1 position of base position p, moved outward (step -1 / +1) past pieces and chain gaps
    v, pc = b2v(c, p)
    if pc: return pc[3] if step < 0 else pc[4]
    for a, b, qa, qb in B[c]:
        if qa < v <= qb: return a + v - qa
    blocks = [(qa, qb, a) for a, b, qa, qb in B[c]]  # nearest block boundary outward
    if step < 0: q = max((x for x in blocks if x[1] < v), key=lambda x: x[1]); return q[2] + q[1] - q[0]
    q = min((x for x in blocks if x[0] >= v), key=lambda x: x[0]); return q[2] + 1
FB = f"{BASE}/{H}.fa"; LB = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FB + ".fai")}
if M == "prep":
    rows = list(csv.DictReader(open(f"{ILL}/concord/{H}.blood.tsv"), delimiter="\t")); F131 = f"illumina/ref/{H}.decoy.fa"
    reg131, reg132, info = [], [], []
    for r in rows:
        pb = int(r["pos"]); L = len(r["ref"]); p2, pc = b2v(r["contig"], pb); p2e, pce = b2v(r["contig"], pb + L - 1)
        if p2 is None or pce or p2e != p2 + L - 1: info.append((r, "in_reassembly_piece")); continue
        p1 = to131(r["contig"], p2)
        if p1 is None or to131(r["contig"], p2 + L - 1) != p1 + L - 1: info.append((r, "in_chain_gap")); continue
        info.append((r, "test")); reg131.append(f"{r['contig']}:{p1 - 30}-{p1 + L + 29}"); reg132.append(f"{r['contig']}:{pb - 30}-{pb + L + 29}")
    def fa_batch(fa, regs):
        open(f"{O}/{H}.regs", "w").write("\n".join(regs) + "\n"); out = []
        for l in sh(f"{ST} faidx {fa} -r {O}/{H}.regs").splitlines():
            if l[0] == ">": out.append(""); continue
            out[-1] += l.upper()
        return out
    s1, s2 = fa_batch(F131, reg131), fa_batch(FB, reg132); k = 0; cand = []; cnt = collections.Counter()
    for r, why in info:
        if why == "test":
            why = "sequence_changed_nearby" if s1[k] != s2[k] else "lifted"; k += 1
        cnt[why] += 1
        if why != "lifted": r["why"] = why; cand.append(r)
    log(f"{H}: {len(rows):,} candidates -> {dict(cnt)}")
    E2 = [(x[0], int(x[1]), len(x[3])) for x in (l.split("\t") for l in gzip.open(f"v132_work/round2/{H}.final.vcf.gz", "rt")) if x[0][0] != "#"]
    keep = []  # round-2 edits are in base coordinates (round2.py v2b)
    for r in cand:
        p, L = int(r["pos"]), len(r["ref"])
        if any(c == r["contig"] and p <= e + l - 1 and e <= p + L - 1 for c, e, l in E2): cnt["overlaps_round2_edit"] += 1; continue
        keep.append(r)
    log(f"{H}: {len(cand)} not lifted by round 2; {len(cand) - len(keep)} overlap a round-2 edit (dropped); {len(keep)} to check")
    W = []
    for r in sorted(keep, key=lambda r: (r["contig"], int(r["pos"]))):
        c, p = r["contig"], int(r["pos"]); s, e = max(1, p - PAD), min(LB[c], p + len(r["ref"]) - 1 + PAD)
        if W and W[-1][0] == c and s <= W[-1][2]: W[-1][2] = max(W[-1][2], e); W[-1][3].append(r)
        else: W.append([c, s, e, [r]])
    with open(f"{O}/{H}.win.regs", "w") as f: [f.write(f"{c}:{s}-{e}\n") for c, s, e, _ in W]
    seqs = fa_batch(FB, [f"{c}:{s}-{e}" for c, s, e, _ in W])
    with open(f"{O}/{H}.windows.fa", "w") as f:
        for (c, s, e, _), q in zip(W, seqs): f.write(f">{c}__{s}\n{q}\n")
    sh(f"{ST} faidx {O}/{H}.windows.fa")
    with open(f"{O}/{H}.cand.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=list(keep[0].keys()) if keep else ["contig"], delimiter="\t", lineterminator="\n"); w.writeheader()
        for c, s, e, rs in W:
            for r in rs: x = dict(r); x["contig"] = f"{c}__{s}"; x["pos"] = str(int(r["pos"]) - s + 1); w.writerow(x)
    log(f"{H}: {len(keep)} candidates in {len(W)} windows ({sum(e - s + 1 for _, s, e, _ in W):,} bp)")
    for tech, x in (("hifi_blood", "map-pb"), ("ont_duplex", "map-ont")):
        mq, fq, n = {}, open(f"{O}/{H}.{tech}.fq", "w"), 0
        for c, s, e, _ in W:
            a, b = end131(c, s, -1), end131(c, e, +1)
            for l in sh(f"{ST} view -F 0x900 -T longref/{SM}.dip.fa longmap/{SM}.{tech}.cram '{c}:{a}-{b}'").splitlines():
                y = l.split("\t")
                if y[0] in mq or y[9] == "*": continue
                q, qq = y[9], y[10]
                if int(y[1]) & 16: q = q[::-1].translate(str.maketrans("ACGTN", "TGCAN")); qq = qq[::-1]
                mq[y[0]] = int(y[4]); fq.write(f"@{y[0]}\n{q}\n+\n{qq}\n"); n += 1
        fq.close()
        raw = sh(f"taskset -c {CORES} {WM} -t 16 -ax {x} -Y -L --eqx {O}/{H}.windows.fa {O}/{H}.{tech}.fq 2> {O}/{H}.{tech}.wm.log")
        out, nm, nt = [], 0, 0
        for l in raw.splitlines():
            if l[0] == "@": out.append(l); continue
            y = l.split("\t")
            if y[0] not in mq: sys.exit(f"ERROR no genome-wide MAPQ for {y[0]}")
            if y[2] != "*": y[4] = str(min(int(y[4]), mq[y[0]]))
            if not int(y[1]) & 0x900: nt += 1; nm += y[2] != "*"
            out.append("\t".join(y))
        open(f"{O}/{H}.{tech}.sam", "w").write("\n".join(out) + "\n")
        sh(f"{ST} sort -o {O}/{H}.{tech}.bam {O}/{H}.{tech}.sam; {ST} index {O}/{H}.{tech}.bam; rm {O}/{H}.{tech}.sam {O}/{H}.{tech}.fq")
        log(f"{H} {tech}: {n:,} reads re-aligned to the windows, primary {nt:,}, mapped {nm:,}")
else:
    R = [r for r in csv.DictReader(open(f"{O}/{H}.rule.tsv"), delimiter="\t") if r["decision"].startswith("correct_")]
    E = [(r["contig"].split("__")[0], int(r["contig"].split("__")[1]) + int(r["pos"]) - 1, r["ref"], r["alt"], r["decision"][8:], r["long_class_used"]) for r in R]
    bed = f"{O}/{H}.e.bed"
    with open(bed, "w") as f: [f.write(f"{e[0]}\t{max(0, e[1] - 51)}\t{e[1] - 1 + len(e[2]) + 50}\n") for e in E]
    cr, ref = f"{ILL}/cram/{H}.element_cell.cram", f"{ILL}/ref/{H}.decoy.fa"
    q = {Q: [int(l.split("\t")[3]) for l in sh(f"{ST} bedcov -Q {Q} -j --reference {ref} {bed} {cr}").splitlines()] for Q in (0, 20)} if E else {0: [], 20: []}
    if not (len(q[0]) == len(q[20]) == len(E)): log("ERROR bedcov row count"); sys.exit(1)
    cnt = collections.Counter(); K = []
    for e, a, b in zip(E, q[0], q[20]):
        dup = b < 0.9 * a; ok = (not dup) or e[5].endswith("long_hom"); cnt[(e[4], "dup" if dup else "unique", "kept" if ok else "dropped")] += 1
        if ok: K.append(e)
    for e in K:
        if sh(f"{ST} faidx {FB} '{e[0]}:{e[1]}-{e[1] + len(e[2]) - 1}' | tail -n +2 | tr -d '\\n'").upper() != e[2].upper(): sys.exit(f"ERROR REF differs from the base at {e[:4]}")
    v = f"{O}/{H}.edits.vcf"
    with open(v, "w") as f:
        f.write("##fileformat=VCFv4.2\n##INFO=<ID=SRC,Number=1,Type=String,Description=\"Correction rule\">\n")
        for c in sorted({e[0] for e in K}): f.write(f"##contig=<ID={c},length={LB[c]}>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for e in sorted(K, key=lambda e: (e[0], e[1])): f.write(f"{e[0]}\t{e[1]}\t.\t{e[2]}\t{e[3]}\t.\tPASS\tSRC=r3_{e[4]}\n")
    subprocess.run([BG, "-f", v], check=True); subprocess.run([BC, "index", "-t", v + ".gz"], check=True)
    log(f"{H}: correct_* {len(E)}; paralog guard {dict(cnt)}; edits written {len(K)}")
