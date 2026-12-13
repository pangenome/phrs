#!/usr/bin/env python3
"""Sites where a haplotype's assembly carries neither of the person's two indel alleles (Element 1/2), fixed with the sister haplotype.
usage: multi_allelic.py HAP OTHER_HAP SAMTOOLS OUT_PREFIX [CHROM]   (e.g. PAN010#1 PAN010#2)
Candidates on HAP (all-to-one short reads): Element cell PASS GT 1/2, GQ >= 20, both ALTs indels, DP between 20 and 2x the median PASS DP of
the same Element VCF (and chromosome), outside the IG/TR/HLA mask; Illumina cell calls the site without the REF allele (GT 1/2, 1/1 or
2/2 with the same ALTs); blood Illumina reads (seg_hist on the blood CRAM, median DP 8, too low for a 1/2 call) must not contradict:
<= 10% of matched blood reads at the assembly length T (no blood reads allowed; count kept in blood_histogram). The repeat unit is the
minimal period of the longest indel sequence; the tract must hold both deletions (T >= deleted length), else undecided_tract. Tract = from the base after the anchor, the indel unit repeated (homopolymer, dinucleotide...) of
assembly length T; alleles T+d1 and T+d2. Element reads (readlen.seg_hist, exact 12 bp flanks, any bases between) must give >= 10 matched
reads, >= 80% of spanning reads matched, >= 25% at each allele length and <= 10% at T ('reads_ok'). The sister haplotype's tract is
located by unique exact flanks of 100, then 50, then 30 bp (+-8 Mb, then the whole chromosome): its length = one allele -> HAP gets the other (correct_multi);
= T -> undecided_sister_same; else undecided_sister_other; not found -> undecided_no_sister.
out: OUT_PREFIX.tsv, OUT_PREFIX.summary.tsv; log on stderr.
"""
import collections, gzip, os, statistics, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from readlen import seg_hist
H, OH, ST, O = sys.argv[1:5]; CH = sys.argv[5] if len(sys.argv) > 5 else None; F, WIN = 100, 8_000_000
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
log(f"start {H} sister {OH} chromosome {CH or 'all'}")
def recs(src):
    for l in gzip.open(f"illumina/dv/{H}.{src}.pb.vcf.gz", "rt"):
        if l[0] == "#": continue
        x = l.rstrip("\n").split("\t")
        if x[6] != "PASS" or (CH and x[0] != f"{H}#{CH}"): continue
        f = dict(zip(x[8].split(":"), x[9].split(":"))); yield x, f
mask = collections.defaultdict(list)
for l in open(f"illumina/immune/{H}.mask.bed"): c, s, e, n = l.split(); mask[c].append((int(s), int(e)))
dps, cand = [], {}; n12 = 0
for x, f in recs("element_cell"):
    dps.append(int(f["DP"])); a = x[4].split(",")
    if len(a) != 2 or sorted(f["GT"].replace("|", "/").split("/")) != ["1", "2"] or int(f["GQ"]) < 20: continue
    if len(a[0]) == len(x[3]) or len(a[1]) == len(x[3]): continue
    n12 += 1
    if any(s <= int(x[1]) - 1 < e for s, e in mask[x[0]]): continue
    cand[(x[0], int(x[1]))] = (x[3], a, int(f["DP"]))
med = statistics.median(dps); cand = {k: v for k, v in cand.items() if 20 <= v[2] < 2 * med}
log(f"Element PASS records {len(dps):,}, median DP {med}; 1/2 GQ>=20 both indels {n12:,}; outside mask and DP in [20, {2 * med}) {len(cand):,}")
for src in ("illumina_cell",):
    ok = set()
    for x, f in recs(src):
        k = (x[0], int(x[1]))
        if k in cand and set(x[4].split(",")) == set(cand[k][1]) and "0" not in f["GT"].replace("|", "/").split("/") and "." not in f["GT"]: ok.add(k)
    cand = {k: v for k, v in cand.items() if k in ok}; log(f"confirmed without REF by {src}: {len(cand):,}")
cache = {}
def chrom(hp, c):
    if (hp, c) not in cache:
        if len(cache) > 4: cache.clear()
        if f"{hp}#{c}" not in {l.split("\t")[0] for l in open(f"illumina/ref/{hp}.decoy.fa.fai")}: cache[(hp, c)] = ""; return ""
        out = subprocess.run([ST, "faidx", f"illumina/ref/{hp}.decoy.fa", f"{hp}#{c}"], capture_output=True, text=True, check=True).stdout
        cache[(hp, c)] = "".join(out.split("\n")[1:]).upper()
    return cache[(hp, c)]
def tract(s, j, u):
    t = 0
    while s[j + t:j + t + len(u)] == u: t += len(u)
    while t < 300 and s[j + t] == u[t % len(u)]: t += 1
    return t
res = []; dec = collections.Counter(); t0 = time.time()
for i, (k, (ref, alts, dp)) in enumerate(sorted(cand.items())):
    ctg, pos = k; c = ctg.split("#")[2]; s = chrom(H, c); j = pos
    if s[j - 1] != ref[0]: log(f"ERROR {ctg}:{pos} anchor mismatch"); sys.exit(1)
    ds = [len(a) - len(ref) for a in alts]; big = max(alts + [ref], key=len)[1:]
    p = next(q for q in range(1, len(big) + 1) if big == (big[:q] * (len(big) // q + 1))[:len(big)]); u = big[:p]
    T = tract(s, j, u); cx = T < len(ref) - 1; L1, L2 = T + ds[0], T + ds[1]
    h, span, mat = seg_hist(ST, f"illumina/ref/{H}.decoy.fa", f"illumina/cram/{H}.element_cell.cram", ctg, s, j, T)
    hb, sb, mb = seg_hist(ST, f"illumina/ref/{H}.decoy.fa", f"illumina/cram/{H}.illumina_blood.cram", ctg, s, j, T)
    tot = sum(h.values()); tb = sum(hb.values())
    ok = tot >= 10 and mat >= 0.8 * span and h[L1] >= 0.25 * tot and h[L2] >= 0.25 * tot and h[T] <= 0.1 * tot
    bok = hb[T] <= 0.1 * tb
    so = chrom(OH, c); ol = None
    if so:
        for fl in (F, 50, 30):
            L, R = s[j - fl:j], s[j + T:j + T + fl]; a = -1
            for lo, hi in ((max(0, j - WIN), j + WIN), (0, len(so))):
                a = so.find(L, lo, hi)
                if a >= 0:
                    if so.find(L, a + 1, hi) >= 0: a = -1
                    break
            b = so.find(R, a + fl, a + fl + T + 300) if a >= 0 else -1
            if b >= 0: ol = b - a - fl; break
    if cx: d, new = "undecided_tract", "."
    elif not ok: d, new = "undecided_reads", "."
    elif not bok: d, new = "undecided_blood", "."
    elif ol is None: d, new = "undecided_no_sister", "."
    elif ol == L1: d, new = "correct_multi", alts[1]
    elif ol == L2: d, new = "correct_multi", alts[0]
    elif ol == T: d, new = "undecided_sister_same", "."
    else: d, new = "undecided_sister_other", "."
    dec[d] += 1
    res.append((ctg, pos, ref, ",".join(alts), T, L1, L2, int(min(L1, L2) < T < max(L1, L2)), span, mat, ",".join(f"{a}:{b}" for a, b in sorted(h.items())), ",".join(f"{a}:{b}" for a, b in sorted(hb.items())) or ".", "." if ol is None else ol, new, d))
    if (i + 1) % 200 == 0: log(f"{i + 1:,} of {len(cand):,}, {time.time() - t0:.0f} s, {dict(dec)}")
with open(f"{O}.tsv", "w") as f:
    f.write("contig\tpos\tref\talts\tasm_len\tallele1_len\tallele2_len\tasm_between_alleles\treads_spanning\treads_matched\tlength_histogram\tblood_histogram\tsister_len\tnew_alt\tdecision\n")
    for x in res: f.write("\t".join(map(str, x)) + "\n")
with open(f"{O}.summary.tsv", "w") as f:
    f.write("decision\tcalls\n")
    for a, b in dec.most_common(): f.write(f"{a}\t{b}\n"); log(f"{a}: {b:,}")
log(f"asm length between the two alleles: {sum(x[7] for x in res):,} of {len(res):,}")
