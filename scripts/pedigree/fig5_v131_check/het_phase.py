#!/usr/bin/env python3
"""Het calls of a child haplotype phased by the parent's inherited copy (Q100 style), for 1-2 bp indels in homopolymers (>= 4) or
dinucleotide repeats (>= 3 units).
usage: het_phase.py CHILD_HAP PARENT_H1 PARENT_H2 SAMTOOLS OUT_PREFIX [CHROM]   (e.g. PAN027#1 PAN010#1 PAN010#2 ... chr1; CHROM limits the run to one chromosome)
Candidates: Element cell PASS 0/1 GQ >= 20 biallelic calls on the child haplotype (all-to-one), outside the IG/TR/HLA mask, whose ALT allele
is also called (0/1 or 1/1, PASS) by Illumina cell and blood Illumina. The run (VCF anchor + 1) is found in each parent haplotype by a unique
exact match of the 100 bp before it and the 100 bp after it (searched within +-8 Mb of the same coordinate, then the whole chromosome); the
inherited parent copy is the one whose 2 kb flanks equal the child's (both equal: 'both'; neither: skipped). The parent copy's length after
the parent's own corrections (PARENT.rule.tsv correct_* rows and PARENT.multi.tsv correct_multi rows) decides: = child ALT length -> correct_het_phased; = child assembly
length -> keep_assembly; else undecided.
out: OUT_PREFIX.tsv, OUT_PREFIX.summary.tsv; log on stderr.
"""
import collections, csv, gzip, os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from readlen import parent_corrections
K, P1, P2, ST, O = sys.argv[1:6]; CH = sys.argv[6] if len(sys.argv) > 6 else None; F, W, WIN = 100, 2000, 8_000_000
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
def calls(hp, src, keep=None):
    h = {}
    for l in gzip.open(f"illumina/dv/{hp}.{src}.pb.vcf.gz", "rt"):
        if l[0] == "#": continue
        x = l.split("\t", 10)
        if x[6] != "PASS" or "," in x[4] or (CH and x[0] != f"{hp}#{CH}"): continue
        k = (x[0], int(x[1]), x[3], x[4])
        if keep is not None and k not in keep: continue
        f = dict(zip(x[8].split(":"), x[9].rstrip("\n").split(":"))); h[k] = (f["GT"].replace("|", "/"), int(f["GQ"]))
    log(f"{hp} {src}: {len(h):,} PASS biallelic records kept"); return h
mask = collections.defaultdict(list)
for l in open(f"illumina/immune/{K}.mask.bed"): c, s, e, n = l.split(); mask[c].append((int(s), int(e)))
fa = {l.split("\t")[0] for l in open(f"illumina/ref/{K}.decoy.fa.fai")}
cache = {}
def chrom(hp, c):
    if (hp, c) not in cache:
        if len(cache) > 8: cache.clear()
        if f"{hp}#{c}" not in {l.split("\t")[0] for l in open(f"illumina/ref/{hp}.decoy.fa.fai")}: cache[(hp, c)] = ""; return ""
        out = subprocess.run([ST, "faidx", f"illumina/ref/{hp}.decoy.fa", f"{hp}#{c}"], capture_output=True, text=True, check=True).stdout
        cache[(hp, c)] = "".join(out.split("\n")[1:]).upper()
    return cache[(hp, c)]
def runlen(s, j): b = s[j]; return len(s[j:j + 300]) - len(s[j:j + 300].lstrip(b))
EL = calls(K, "element_cell"); cand = {}
for k, (gt, gq) in EL.items():
    if gt != "0/1" or gq < 20 or len(k[2]) == len(k[3]) or abs(len(k[2]) - len(k[3])) > 2: continue
    if any(s <= k[1] - 1 < e for s, e in mask[k[0]]): continue
    cand[k] = gq
log(f"{len(cand):,} Element het 1-2 bp indels outside the mask")
IL, BL = calls(K, "illumina_cell", cand), calls(K, "illumina_blood", cand)
cand = {k: v for k, v in cand.items() if IL.get(k, ("0/0",))[0] in ("0/1", "1/1") and BL.get(k, ("0/0",))[0] in ("0/1", "1/1")}
log(f"{len(cand):,} with the ALT also in Illumina cell and blood Illumina")
corr = {**parent_corrections(P1, log), **parent_corrections(P2, log)}
log(f"{len(corr):,} parent corrections loaded, chromosome {CH or 'all'}")
def find(s, L, R, near):
    for lo, hi in ((max(0, near - WIN), near + WIN), (0, len(s))):
        i = s.find(L, lo, hi)
        if i >= 0 and s.find(L, i + 1, hi) < 0:
            j = i + F; n = runlen(s, j)
            return (j, n) if s[j + n:j + n + F] == R else None
    return None
res = []; t0 = time.time()
for i, k in enumerate(sorted(cand)):
    ctg, pos, ref, alt = k; c = ctg.split("#")[2]; sk = chrom(K, c); j = pos; n = runlen(sk, j); u = sk[j:j + 2]; m = 0
    while sk[j + 2 * m:j + 2 * m + 2] == u: m += 1
    if not (n >= 4 or (u[0] != u[1] and m >= 3)): continue
    L, R = sk[j - F:j], sk[j + n:j + n + F]; fl = sk[j - F - W:j - F] + sk[j + n + F:j + n + F + W]; got = []
    for hp in (P1, P2):
        sp = chrom(hp, c); x = find(sp, L, R, j) if sp else None
        if x is None: continue
        jp, npl = x; same = sp[jp - F - W:jp - F] + sp[jp + npl + F:jp + npl + F + W] == fl
        d = corr.get((f"{hp}#{c}", jp), 0); got.append((hp, same, npl, npl + d))
    src = [g for g in got if g[1]]; d = len(alt) - len(ref)
    if not src: dec, pl = "undecided_no_parent_copy", None
    elif len({g[3] for g in src}) > 1: dec, pl = "undecided_parents_differ", None
    else:
        pl = src[0][3]; dec = "correct_het_phased" if pl == n + d else "keep_assembly" if pl == n else "undecided_parent_other_length"
    res.append((ctg, pos, ref, alt, n, n + d, "+".join(g[0] for g in src) or ".", pl, dec))
    if (i + 1) % 5000 == 0: log(f"{i + 1:,} of {len(cand):,}, {time.time() - t0:.0f} s")
with open(f"{O}.tsv", "w") as f:
    f.write("contig\tpos\tref\talt\tchild_asm_len\tchild_alt_len\tparent_copy\tparent_corrected_len\tdecision\n")
    for x in res: f.write("\t".join(map(str, x)) + "\n")
c = collections.Counter(x[-1] for x in res)
with open(f"{O}.summary.tsv", "w") as f:
    f.write("decision\tcalls\n")
    for k2, v in sorted(c.items(), key=lambda x: -x[1]): f.write(f"{k2}\t{v}\n"); log(f"{k2}: {v:,}")
