#!/usr/bin/env python3
"""What the blood Illumina reads say at the shared Illumina+Element (cell line) hom-alt candidates of one haplotype.
usage: blood_check.py CONCORD.tsv MASK.bed BLOOD.vcf.gz BLOOD.g.vcf.gz OUT_PREFIX   (CONCORD = short_concord.py .tsv, MASK = immune_mask.sh)
Per candidate (filter level all / GQ>=20 / GQ>=20+DP, outside the IG/TR/HLA mask) the blood class:
  hom_same = blood PASS 1/1 with the same REF and ALT (confirmed); het_same = blood PASS 0/1 same allele; other_call = a blood record at
  the position with another allele or filter; ref_block = no blood record, position inside a gVCF 0/0 block (blood carries the assembly base:
  the cell-line allele is not in the blood); no_data = neither.
out: OUT_PREFIX.tsv (candidates + blood class, GT, GQ, DP), OUT_PREFIX.summary.tsv; log on stderr.
"""
import bisect, collections, csv, gzip, sys, time
C, M, V, G, O = sys.argv[1:6]
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
mask = collections.defaultdict(list)
for l in open(M): c, s, e, n = l.split(); mask[c].append((int(s), int(e)))
rows = list(csv.DictReader(open(C), delimiter="\t")); inm = lambda r: any(s <= int(r["pos"]) - 1 < e for s, e in mask[r["contig"]])
cand = [r for r in rows if not inm(r)]; log(f"{len(rows):,} candidates, {len(rows) - len(cand):,} inside the IG/TR/HLA mask, {len(cand):,} kept")
want = {(r["contig"], int(r["pos"])) for r in cand}; rec = {}
for l in gzip.open(V, "rt"):
    if l[0] == "#": continue
    x = l.rstrip("\n").split("\t")
    if (x[0], int(x[1])) in want: f = dict(zip(x[8].split(":"), x[9].split(":"))); rec[(x[0], int(x[1]))] = (x[3], x[4], x[6], f.get("GT"), f.get("GQ"), f.get("DP"))
log(f"{V}: {len(rec):,} candidate positions with a record")
pos = collections.defaultdict(list)
for c, p in want - set(rec): pos[c].append(p)
for c in pos: pos[c].sort()
blk = {}
for l in gzip.open(G, "rt"):
    if l[0] == "#": continue
    x = l.split("\t", 10)
    if x[0] not in pos or x[4] != "<*>": continue
    s = int(x[1]); e = int(x[7].split("END=")[1].split(";")[0]) if "END=" in x[7] else s; ps = pos[x[0]]; i = bisect.bisect_left(ps, s)
    while i < len(ps) and ps[i] <= e:
        f = dict(zip(x[8].split(":"), x[9].rstrip("\n").split(":"))); blk[(x[0], ps[i])] = (f.get("GT"), f.get("GQ"), f.get("MIN_DP") or f.get("DP")); i += 1
log(f"{G}: {len(blk):,} candidate positions inside a reference block")
def cls(r):
    k = (r["contig"], int(r["pos"]))
    if k in rec:
        ref, alt, flt, gt, gq, dp = rec[k]; gt2 = (gt or "").replace("|", "/")
        if flt == "PASS" and ref == r["ref"] and alt == r["alt"]: return ("hom_same" if gt2 == "1/1" else "het_same" if gt2 == "0/1" else "other_call"), gt, gq, dp
        return "other_call", f"{flt}:{gt}", gq, dp
    if k in blk: return ("ref_block" if blk[k][0] in ("0/0", "0|0") else "no_data"), *blk[k]
    return "no_data", ".", ".", "."
lv = [("all shared", lambda r: True), ("GQ>=20 in both", lambda r: int(r["GQ_illumina"]) >= 20 and int(r["GQ_element"]) >= 20), ("GQ>=20 and DP_ok", lambda r: int(r["GQ_illumina"]) >= 20 and int(r["GQ_element"]) >= 20 and r["DP_ok"] == "1")]
with open(f"{O}.tsv", "w") as f:
    f.write("\t".join(list(rows[0].keys()) + ["blood_class", "blood_GT", "blood_GQ", "blood_DP"]) + "\n")
    for r in cand: f.write("\t".join(list(r.values()) + [str(v) for v in cls(r)]) + "\n")
CL = ["hom_same", "het_same", "other_call", "ref_block", "no_data"]
with open(f"{O}.summary.tsv", "w") as f:
    f.write("level\tcandidates\t" + "\t".join(CL) + "\n")
    for n, ok in lv:
        s = [r for r in cand if ok(r)]; c = collections.Counter(cls(r)[0] for r in s)
        f.write(f"{n}\t{len(s)}\t" + "\t".join(str(c[k]) for k in CL) + "\n"); log(f"{n}: {len(s):,} {dict(c)}")
log(f"wrote {O}.tsv, {O}.summary.tsv")
