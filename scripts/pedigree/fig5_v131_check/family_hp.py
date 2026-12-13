#!/usr/bin/env python3
"""Family check of homopolymer corrections: for each correct_repeat call of a parent haplotype, the same run in the child's haplotype
inherited from that parent, with the child's own short-read calls.
usage: family_hp.py RULE.tsv PARENT_HAP OTHER_PARENT_HAP CHILD_HAP SAMTOOLS OUT_PREFIX   (e.g. PAN011#1 PAN011#2 PAN027#2)
Per call: run = bases equal to the first base after the VCF anchor, in the parent assembly; L, R = 100 bp before and after the run. The run is
found in the child and in the other parent haplotype by a unique exact match of L, then the run, then R. Origin of the child copy: the
2 kb before L and after R equal to the parent haplotype only (parent), to the other only (other), to both (both), to neither (neither).
Child correction: hom-alt PASS GQ >= 20 at the child's anchor in both its Illumina cell and Element cell Parabricks VCFs (length change).
out: OUT_PREFIX.tsv, OUT_PREFIX.summary.tsv (origin x parent corrected length vs child corrected length); log on stderr.
"""
import collections, csv, gzip, subprocess, sys, time
RU, P, Q, K, ST, O = sys.argv[1:7]; F, W = 100, 2000
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
rows = [r for r in csv.DictReader(open(RU), delimiter="\t") if r["decision"] == "correct_repeat"]; log(f"{len(rows):,} correct_repeat calls of {P}")
seqcache = {}
def chrom(hp, c):
    k = (hp, c)
    if k not in seqcache:
        seqcache.clear() if len(seqcache) > 6 else None
        if f"{hp}#{c}" not in {l.split("\t")[0] for l in open(f"illumina/ref/{hp}.decoy.fa.fai")}:  # PAN011#2 has chrY, no chrX
            log(f"{hp} has no {c}: other-parent copy absent"); seqcache[k] = ""; return ""
        out = subprocess.run([ST, "faidx", f"illumina/ref/{hp}.decoy.fa", f"{hp}#{c}"], capture_output=True, text=True, check=True).stdout
        seqcache[k] = "".join(out.split("\n")[1:]).upper()
    return seqcache[k]
def homs(hp, src):
    h = {}
    for l in gzip.open(f"illumina/dv/{hp}.{src}.pb.vcf.gz", "rt"):
        if l[0] == "#": continue
        x = l.split("\t", 10)
        if x[6] != "PASS" or "," in x[4]: continue
        f = dict(zip(x[8].split(":"), x[9].rstrip("\n").split(":")))
        if f["GT"] in ("1/1", "1|1") and int(f["GQ"]) >= 20: h[(x[0], int(x[1]))] = len(x[4]) - len(x[3])
    log(f"{hp} {src}: {len(h):,} hom-alt PASS GQ>=20"); return h
KI, KE = homs(K, "illumina_cell"), homs(K, "element_cell")
def locate(s, L, b, R):  # unique L, then a run of base b, then R; returns (start of run, run length) or None
    i = s.find(L)
    if i < 0 or s.find(L, i + 1) >= 0: return None
    j = i + len(L); n = len(s[j:j + 200]) - len(s[j:j + 200].lstrip(b))
    return (j, n) if s[j + n:j + n + len(R)] == R else None
res = []
for r in sorted(rows, key=lambda r: (r["contig"], int(r["pos"]))):
    c = r["contig"].split("#")[2]; sp = chrom(P, c); a = int(r["pos"])  # 1-based anchor = 0-based index of the run start
    b = sp[a]; n = len(sp[a:a + 200]) - len(sp[a:a + 200].lstrip(b)); L, R = sp[a - F:a], sp[a + n:a + n + F]
    d = len(r["alt"]) - len(r["ref"]); sk, sq = chrom(K, c), chrom(Q, c); lk, lq = locate(sk, L, b, R), locate(sq, L, b, R)
    if lk is None: res.append((r, b, n, n + d, None, None, None, "child_not_found")); continue
    j, nk = lk; ck = sk[j - F - W:j - F] + sk[j + nk + F:j + nk + F + W]
    inp = ck == sp[a - F - W:a - F] + sp[a + n + F:a + n + F + W]
    inq = lq is not None and ck == sq[lq[0] - F - W:lq[0] - F] + sq[lq[0] + lq[1] + F:lq[0] + lq[1] + F + W]
    org = "both" if inp and inq else "parent" if inp else "other" if inq else "neither"
    key = (f"{K}#{c}", j); dk = KI.get(key) if KI.get(key) == KE.get(key) else None
    res.append((r, b, n, n + d, nk, nk + (dk or 0), lq[1] if lq else None, org))
log(f"located {sum(x[4] is not None for x in res):,} of {len(res):,} in {K}")
with open(f"{O}.tsv", "w") as f:
    f.write("contig\tpos\tbase\tparent_asm_len\tparent_corrected_len\tchild_asm_len\tchild_corrected_len\tother_parent_asm_len\tchild_origin\n")
    for r, b, n, nc, nk, nkc, nq, org in res: f.write(f"{r['contig']}\t{r['pos']}\t{b}\t{n}\t{nc}\t{nk}\t{nkc}\t{nq}\t{org}\n")
t = collections.Counter()
for r, b, n, nc, nk, nkc, nq, org in res:
    if nk is None: t[(org, "-")] += 1; continue
    t[(org, "child = parent corrected" if nkc == nc else "child = parent assembly" if nkc == n else "child other length")] += 1
with open(f"{O}.summary.tsv", "w") as f:
    f.write("child_origin\tcomparison\tcalls\n")
    for k in sorted(t): f.write(f"{k[0]}\t{k[1]}\t{t[k]}\n"); log(f"{k[0]} | {k[1]}: {t[k]:,}")
