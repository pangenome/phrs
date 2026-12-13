#!/usr/bin/env python3
"""Relatives' evidence for the undecided_repeat_blood_not_hom candidates of one haplotype (user 2026-12-11, option 2; measurement, no change).
usage: rel_check.py HAP SAMTOOLS OUT_PREFIX   (run in washu_v131; e.g. PAN011#2)
Rows: illumina/concord/HAP.rule.tsv decision undecided_repeat_blood_not_hom (Illumina and Element cell 1/1, 1-2 bp indel in a homopolymer >= 4 or
dinucleotide repeat >= 3 units, blood Illumina not 1/1). Tract = the periodic run (period 1 or 2) after the VCF anchor, length T on v1.3.1;
ALT length A = T + len(alt) - len(ref). The tract is searched in the relatives' haplotypes along the lines of descent (PAN010 and PAN011: PAN027 haplotype 1 resp. 2
and PAN028; PAN027 haplotype 1 resp. 2: PAN010 resp. PAN011 and PAN028; PAN028: PAN027, PAN010, PAN011; v1.3.1, illumina/ref) by unique exact
100 bp flanks (+-8 Mb, then the whole chromosome); a relative copy counts only when its 2 kb flanks equal those of HAP (identical by descent).
Its length after the relative's own corrections (readlen.parent_corrections) = rl; the relative's other haplotype, found the same way, = ro.
Relative's Element cell reads at the copy (readlen.seg_hist, primary MAPQ >= 1, exact 12 bp flanks): reads, reads at A, reads at T.
per relative copy: support = reads >= 10, rl == A, reads at A >= 25% and reads at {A, ro} >= 80%; against = reads >= 10, rl == T, reads at A < 10%
and reads at {T, ro} >= 80%; otherwise none. fail_flank_variant if < 80% of spanning reads match both flanks.
verdict: apply_relatives (>= 1 support, 0 against), keep_relatives (>= 1 against, 0 support), conflict (both), no_copy (no IBD copy), undecided.
out: OUT_PREFIX.tsv (one row per candidate), OUT_PREFIX.copies.tsv (one row per relative copy), OUT_PREFIX.summary.tsv; log on stderr."""
import collections, csv, os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from readlen import seg_hist, parent_corrections
H, ST, O = sys.argv[1:4]; F, W, WIN = 100, 2000, 8_000_000
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
SM = H.split("#")[0]
LINE = {"PAN010": ["PAN027#1", "PAN028#1", "PAN028#2"], "PAN011": ["PAN027#2", "PAN028#1", "PAN028#2"], "PAN028": ["PAN027#1", "PAN027#2", "PAN010#1", "PAN010#2", "PAN011#1", "PAN011#2"],
        "PAN027#1": ["PAN010#1", "PAN010#2", "PAN028#1", "PAN028#2"], "PAN027#2": ["PAN011#1", "PAN011#2", "PAN028#1", "PAN028#2"]}
REL = LINE[H] if SM == "PAN027" else LINE[SM]
cache = {}
def chrom(hp, c):
    if (hp, c) not in cache:
        if cache and next(iter(cache))[1] != c: cache.clear()
        if f"{hp}#{c}" not in {l.split("\t")[0] for l in open(f"illumina/ref/{hp}.decoy.fa.fai")}: cache[(hp, c)] = ""; return ""
        out = subprocess.run([ST, "faidx", f"illumina/ref/{hp}.decoy.fa", f"{hp}#{c}"], capture_output=True, text=True, check=True).stdout
        cache[(hp, c)] = "".join(out.split("\n")[1:]).upper()
    return cache[(hp, c)]
def tract(s, j):
    hp = len(s[j:j + 300]) - len(s[j:j + 300].lstrip(s[j]))
    if hp >= 4: return hp
    u = s[j:j + 2]; k = 0
    while s[j + 2 * k:j + 2 * k + 2] == u: k += 1
    return 2 * k + (s[j + 2 * k] == u[0])
def find(s, L, R, near):
    for lo, hi in ((max(0, near - WIN), near + WIN), (0, len(s))):
        i = s.find(L, lo, hi)
        if i >= 0 and s.find(L, i + 1, hi) < 0:
            j = i + F; n = tract(s, j)
            return (j, n) if s[j + n:j + n + F] == R else None
    return None
corr = {}
for hp in REL: corr.update(parent_corrections(hp, log))
rows = sorted((r for r in csv.DictReader(open(f"illumina/concord/{H}.rule.tsv"), delimiter="\t") if r["decision"] == "undecided_repeat_blood_not_hom"),
              key=lambda r: (r["contig"], int(r["pos"])))
log(f"{H}: {len(rows):,} undecided_repeat_blood_not_hom rows, relatives {REL}")
res, cps, V, t0 = [], [], collections.Counter(), time.time()
for i, r in enumerate(rows):
    c = r["contig"].split("#")[2]; s = chrom(H, c); j = int(r["pos"]); T = tract(s, j); A = T + len(r["alt"]) - len(r["ref"])
    L, R, L2, R2 = s[j - F:j], s[j + T:j + T + F], s[j - W:j], s[j + T:j + T + W]; ev = collections.Counter()
    for hp in REL:
        sr = chrom(hp, c)
        if not sr: continue
        x = find(sr, L, R, j)
        if x is None: continue
        jr, tr = x
        if sr[jr - W:jr] != L2 or sr[jr + tr:jr + tr + W] != R2: continue
        oh = hp[:-1] + ("2" if hp[-1] == "1" else "1"); so = chrom(oh, c); y = find(so, L, R, jr) if so else None
        rl = tr + corr.get((f"{hp}#{c}", jr), 0); ro = y[1] + corr.get((f"{oh}#{c}", y[0]), 0) if y else None
        h, span, mat = seg_hist(ST, f"illumina/ref/{hp}.decoy.fa", f"illumina/cram/{hp}.element_cell.cram", f"{hp}#{c}", sr, jr, tr)
        tot = sum(h.values()); EA = {A} | ({ro} if ro is not None else set()); ET = {T} | ({ro} if ro is not None else set())
        if tot >= 10 and mat < 0.8 * span: e = "fail_flank_variant"
        elif tot >= 10 and rl == A and h[A] >= 0.25 * tot and sum(h[k] for k in EA) >= 0.8 * tot: e = "support"
        elif tot >= 10 and rl == T and h[A] < 0.1 * tot and sum(h[k] for k in ET) >= 0.8 * tot: e = "against"
        else: e = "none"
        ev[e] += 1
        cps.append([H, r["contig"], r["pos"], T, A, hp, jr, tr, rl, "." if ro is None else ro, span, tot, h[A], h[T], ",".join(f"{k}:{v}" for k, v in sorted(h.items())), e])
    v = ("no_copy" if not ev else "conflict" if ev["support"] and ev["against"] else "apply_relatives" if ev["support"] else
         "keep_relatives" if ev["against"] else "undecided")
    V[v] += 1; res.append([r["contig"], r["pos"], r["ref_len"], r["alt_len"], r["blood_class"], r["long_class"], T, A, sum(ev.values()), ev["support"], ev["against"], v])
    if (i + 1) % 50 == 0: log(f"{i + 1} of {len(rows)}, {time.time() - t0:.0f} s, {dict(V)}")
with open(f"{O}.tsv", "w") as f:
    f.write("contig\tpos\tref_len\talt_len\tblood_class\tlong_class\ttract_len\talt_tract_len\tibd_copies\tsupport\tagainst\tverdict\n")
    [f.write("\t".join(map(str, x)) + "\n") for x in res]
with open(f"{O}.copies.tsv", "w") as f:
    f.write("hap\tcontig\tpos\ttract_len\talt_tract_len\trelative_hap\trel_start0\trel_tract_len\trel_corrected_len\trel_other_hap_len\treads_spanning\treads\treads_at_alt\treads_at_asm\tlength_histogram\tevidence\n")
    [f.write("\t".join(map(str, x)) + "\n") for x in cps]
with open(f"{O}.summary.tsv", "w") as f:
    f.write("verdict\tcandidates\n"); [f.write(f"{k}\t{v}\n") for k, v in V.most_common()]
log(f"DONE {H}: {dict(V)}, relative copies {len(cps)}")
