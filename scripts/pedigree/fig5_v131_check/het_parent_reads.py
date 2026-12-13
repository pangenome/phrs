#!/usr/bin/env python3
"""Read-level check of the parent copy behind each correct_het_phased call of het_phase.py.
usage: het_parent_reads.py CHILD_HAP PARENT_H1 PARENT_H2 SAMTOOLS OUT_PREFIX
For each correct_het_phased row of illumina/concord/CHILD.het.tsv: the run is found in the inherited parent haplotype (first one listed in
parent_copy) and in the parent's other haplotype by unique exact 100 bp flanks, as het_phase.py. Parent Element cell reads (all-to-one CRAM
on the inherited haplotype, so it holds reads of both parental haplotypes) give one run length per primary MAPQ >= 1 read holding the exact
12 bp before and after the run, any bases between (readlen.seg_hist, so a SNV inside the run is kept); fail_flank_variant if < 80% of
spanning reads match both flanks. Expected lengths = {inherited copy length after the parent's corrections (pl), other haplotype length after its corrections (m)}.
pass: reads >= 10, reads at pl >= 25% and reads at expected lengths >= 80% (if pl == m: reads at pl >= 80%).
out: OUT_PREFIX.tsv (row + pl, m, reads, reads_at_pl, reads_expected, histogram, verdict), OUT_PREFIX.summary.tsv; log on stderr.
"""
import collections, csv, os, re, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from readlen import seg_hist, parent_corrections
K, P1, P2, ST, O = sys.argv[1:6]; F, A, WIN = 100, 12, 8_000_000
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
cache = {}
def chrom(hp, c):
    if (hp, c) not in cache:
        if len(cache) > 8: cache.clear()
        if f"{hp}#{c}" not in {l.split("\t")[0] for l in open(f"illumina/ref/{hp}.decoy.fa.fai")}: cache[(hp, c)] = ""; return ""
        out = subprocess.run([ST, "faidx", f"illumina/ref/{hp}.decoy.fa", f"{hp}#{c}"], capture_output=True, text=True, check=True).stdout
        cache[(hp, c)] = "".join(out.split("\n")[1:]).upper()
    return cache[(hp, c)]
def runlen(s, j): b = s[j]; return len(s[j:j + 300]) - len(s[j:j + 300].lstrip(b))
def find(s, L, R, near):
    for lo, hi in ((max(0, near - WIN), near + WIN), (0, len(s))):
        i = s.find(L, lo, hi)
        if i >= 0 and s.find(L, i + 1, hi) < 0:
            j = i + F; n = runlen(s, j)
            return (j, n) if s[j + n:j + n + F] == R else None
    return None
corr = {**parent_corrections(P1, log), **parent_corrections(P2, log)}
rows = [r for r in csv.DictReader(open(f"illumina/concord/{K}.het.tsv"), delimiter="\t") if r["decision"] == "correct_het_phased"]
log(f"{len(rows):,} correct_het_phased rows of {K}, parents {P1} {P2}")
res = []; v = collections.Counter(); t0 = time.time()
for i, r in enumerate(rows):
    c = r["contig"].split("#")[2]; j = int(r["pos"]); sk = chrom(K, c); n = int(r["child_asm_len"]); b = sk[j]
    L, R = sk[j - F:j], sk[j + n:j + n + F]; hp = r["parent_copy"].split("+")[0]; oh = P2 if hp == P1 else P1; pl = int(r["parent_corrected_len"])
    x = find(chrom(hp, c), L, R, j)
    if x is None: log(f"ERROR {K} {r['contig']}:{j} not found again in {hp}"); sys.exit(1)
    jp, npl = x; so = chrom(oh, c); y = find(so, L, R, j) if so else None; m = y[1] + corr.get((f"{oh}#{c}", y[0]), 0) if y else None
    sp = chrom(hp, c); h, span, mat = seg_hist(ST, f"illumina/ref/{hp}.decoy.fa", f"illumina/cram/{hp}.element_cell.cram", f"{hp}#{c}", sp, jp, npl)
    tot = sum(h.values()); E = {pl} | ({m} if m is not None else set()); ne = sum(h[e] for e in E)
    if tot < 10: ver = "fail_low_reads"
    elif mat < 0.8 * span: ver = "fail_flank_variant"
    elif pl == m: ver = "pass" if h[pl] >= 0.8 * tot else "fail"
    else: ver = "pass" if h[pl] >= 0.25 * tot and ne >= 0.8 * tot else "fail"
    v[ver] += 1
    res.append(list(r.values()) + [hp, pl, "." if m is None else m, span, tot, h[pl], ne, ",".join(f"{k}:{c2}" for k, c2 in sorted(h.items())), ver])
    if (i + 1) % 100 == 0: log(f"{i + 1} of {len(rows)}, {time.time() - t0:.0f} s, {dict(v)}")
with open(f"{O}.tsv", "w") as f:
    f.write("\t".join(list(rows[0].keys()) + ["parent_hap_checked", "pl", "other_hap_len", "parent_reads_spanning", "parent_reads", "reads_at_pl", "reads_expected", "length_histogram", "verdict"]) + "\n")
    for x in res: f.write("\t".join(map(str, x)) + "\n")
with open(f"{O}.summary.tsv", "w") as f:
    f.write("verdict\tcalls\n")
    for k2, c2 in v.most_common(): f.write(f"{k2}\t{c2}\n"); log(f"{k2}: {c2}")
