#!/usr/bin/env python3
"""Candidate corrections from short reads, Q100 round-1 style: homozygous-alternative PASS calls of Parabricks deepvariant that Illumina
and Element both make (same contig, POS, REF, ALT), on one haplotype of the all-to-one references.
usage: short_concord.py ILLUMINA.vcf.gz ELEMENT.vcf.gz OUT_PREFIX
out: OUT_PREFIX.tsv (one row per shared hom-alt call: contig, pos, ref, alt, ref_len, alt_len, kind, GQ and DP in each technology, DP_ok = DP >= 20 and < 2x the median PASS DP in both),
     OUT_PREFIX.summary.tsv (counts per filter); log on stderr.
"""
import gzip, statistics, sys, time
I, E, O = sys.argv[1:4]
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
def load(p):
    hom, dps, n = {}, [], 0
    for l in gzip.open(p, "rt"):
        if l[0] == "#": continue
        n += 1; x = l.rstrip("\n").split("\t")
        if x[6] != "PASS": continue
        f = dict(zip(x[8].split(":"), x[9].split(":"))); dp = int(f["DP"]); dps.append(dp)
        if f["GT"] in ("1/1", "1|1") and "," not in x[4]: hom[(x[0], int(x[1]), x[3], x[4])] = (int(f["GQ"]), dp)
    md = statistics.median(dps); log(f"{p}: {n:,} records, {len(dps):,} PASS (median DP {md}), {len(hom):,} hom-alt PASS biallelic"); return hom, md
(hi, mi), (he, me) = load(I), load(E)
both = sorted(set(hi) & set(he)); log(f"shared hom-alt: {len(both):,}; only Illumina {len(set(hi) - set(he)):,}; only Element {len(set(he) - set(hi)):,}")
kind = lambda k: "snv" if len(k[2]) == len(k[3]) == 1 else ("mnv" if len(k[2]) == len(k[3]) else ("indel<50" if abs(len(k[2]) - len(k[3])) < 50 else "indel>=50"))
with open(f"{O}.tsv", "w") as f:
    f.write("contig\tpos\tref\talt\tref_len\talt_len\tkind\tGQ_illumina\tDP_illumina\tGQ_element\tDP_element\tDP_ok\n")
    for k in both: f.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{len(k[2])}\t{len(k[3])}\t{kind(k)}\t{hi[k][0]}\t{hi[k][1]}\t{he[k][0]}\t{he[k][1]}\t{int(20 <= hi[k][1] < 2 * mi and 20 <= he[k][1] < 2 * me)}\n")
filt = [("shared hom-alt PASS", lambda k: True),
        ("GQ>=20 in both", lambda k: hi[k][0] >= 20 and he[k][0] >= 20),
        ("GQ>=20 and DP>=20 and DP<2x median in both", lambda k: hi[k][0] >= 20 and he[k][0] >= 20 and 20 <= hi[k][1] < 2 * mi and 20 <= he[k][1] < 2 * me)]
with open(f"{O}.summary.tsv", "w") as f:
    f.write("filter\tcalls\tsnv\tmnv\tindel<50\tindel>=50\n")
    for name, ok in filt:
        s = [k for k in both if ok(k)]; c = {t: sum(kind(k) == t for k in s) for t in ("snv", "mnv", "indel<50", "indel>=50")}
        f.write(f"{name}\t{len(s)}\t{c['snv']}\t{c['mnv']}\t{c['indel<50']}\t{c['indel>=50']}\n"); log(f"{name}: {len(s):,} {c}")
log(f"wrote {O}.tsv and {O}.summary.tsv")
