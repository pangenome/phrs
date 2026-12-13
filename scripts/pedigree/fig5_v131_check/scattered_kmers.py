#!/usr/bin/env python3
"""What lies under the Merqury error k-mers outside the dense regions (user 2026-12-11: another round only if more k-mers can be corrected).
usage: scattered_kmers.py OUT_PREFIX   (run in washu_v131; analysis only)
in: merqury/v132full/SM/SM_hapH_only.bed.gz (error k-mers on the v1.3.2 full build), v132_work/reasm/candidates.tsv (dense regions on the
same build: 10 kb windows >= 200 error k-mers, merged), illumina_v132/dv/HAP.{illumina_cell,element_cell,illumina_blood}.pb.vcf.gz (DeepVariant
on the same build). Overlapping error k-mers are merged into clusters (one cluster = one or a few nearby differences); clusters inside a
dense region are counted apart. Per scattered cluster: the Illumina cell and Element cell calls within the cluster span (PASS only), class =
hom_alt_both (1/1 in both), het_both (0/1 in both), multi (1/2 in either), one_source (a PASS call in one of the two), no_call.
out: OUT_PREFIX.tsv (hap, class, clusters, error k-mers), log on stderr."""
import sys, gzip, collections, bisect, datetime
O = sys.argv[1]; log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {m}", file=sys.stderr, flush=True)
D = collections.defaultdict(list)
for l in open("v132_work/reasm/candidates.tsv"):
    x = l.split("\t")
    if x[0] != "hap": D[(x[0], x[1])].append((int(x[2]) - 1, int(x[3])))
def calls(H, s):
    C = collections.defaultdict(list)
    for l in gzip.open(f"illumina_v132/dv/{H}.{s}.pb.vcf.gz", "rt"):
        if l[0] == "#": continue
        x = l.split("\t", 10)
        if x[6] != "PASS": continue
        C[x[0]].append((int(x[1]) - 1, int(x[1]) - 1 + len(x[3]), x[9].split(":")[0].replace("|", "/")))
    for c in C: C[c].sort()
    return C
res = collections.Counter(); kmers = collections.Counter()
for SM in ("PAN010", "PAN011", "PAN027", "PAN028"):
    for h in (1, 2):
        H = f"{SM}#{h}"; cl = []
        for l in gzip.open(f"merqury/v132full/{SM}/{SM}_hap{h}_only.bed.gz", "rt"):
            c, s, e = l.split()[:3]; s, e = int(s), int(e)
            if cl and cl[-1][0] == c and s <= cl[-1][2]: cl[-1][2] = max(cl[-1][2], e); cl[-1][3] += 1
            else: cl.append([c, s, e, 1])
        CA, CE = calls(H, "illumina_cell"), calls(H, "element_cell"); n = collections.Counter()
        for c, s, e, k in cl:
            if any(a < e and s < b for a, b in D[(H, c)]): cl_ = "dense_region"
            else:
                def gts(C):
                    v = C[c]; i = bisect.bisect_left(v, (s - 50,))
                    return [g for a, b, g in v[i:i + 50] if a < e and s < b]
                ga, ge = gts(CA), gts(CE)
                if "1/2" in ga or "1/2" in ge: cl_ = "multi"
                elif "1/1" in ga and "1/1" in ge: cl_ = "hom_alt_both"
                elif "0/1" in ga and "0/1" in ge: cl_ = "het_both"
                elif ga or ge: cl_ = "one_source"
                else: cl_ = "no_call"
            res[(H, cl_)] += 1; kmers[(H, cl_)] += k; n[cl_] += k
        log(f"{H}: {len(cl):,} clusters, {sum(x[3] for x in cl):,} error k-mers; k-mers per class {dict(n)}")
with open(f"{O}.tsv", "w") as f:
    f.write("hap\tclass\tclusters\terror_kmers\n"); [f.write(f"{h}\t{c}\t{res[(h, c)]}\t{kmers[(h, c)]}\n") for h, c in sorted(res)]
T = collections.Counter(); N = collections.Counter()
for (h, c), v in kmers.items(): T[c] += v; N[c] += res[(h, c)]
log(f"DONE all haplotypes: {{class: (clusters, error k-mers)}} {{ {', '.join(f'{c}: ({N[c]:,}, {T[c]:,})' for c in T)} }}")
