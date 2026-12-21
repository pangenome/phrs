#!/usr/bin/env python3
"""For each run of a pedigree_runs.runs.tsv: the PAF records from the query interval to the same chromosome of the parent (either haplotype),
in the raw PAF and in the N=18-filtered PAF of one scan. Per run: bases covered, and identity (matches / block length) and length of the
longest such record, raw and filtered.
usage: run_same_chrom_cover.py RUNS.tsv OUT.tsv TRANSMISSION:RAW_PAF.gz:FILTERED_PAF.gz ..."""
import csv, gzip, re, sys, time, collections
log = lambda *a: print(time.strftime("[%F %T %Z]"), *a, file=sys.stderr, flush=True)
chrom = lambda s: re.search(r"(chr[0-9XYM]+)$", s).group(1)  # PAN027#2#chr13 and PAN011#joint#h2_chr13 -> chr13
runs = []
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    m = re.match(r"(.+):(\d+)-(\d+)$", r["query"]); runs.append((r["transmission"], r["run_id"], r["category"], m[1], int(m[2]), int(m[3])))
log("runs", len(runs), "from", sys.argv[1])
def covered(iv):
    n, e = 0, -1
    for a, b in sorted(iv):
        if b > e: n += b - max(a, e); e = b
    return n
res = {}
for spec in sys.argv[3:]:
    tr, raw, filt = spec.split(":")
    mine = [x for x in runs if x[0] == tr]; byq = collections.defaultdict(list)
    for x in mine: byq[x[3]].append(x)
    for label, paf in (("raw", raw), ("filtered", filt)):
        iv, best = collections.defaultdict(list), {}; n = k = 0
        for l in gzip.open(paf, "rt"):
            n += 1; f = l.split("\t", 12)
            if f[0] not in byq or chrom(f[0]) != chrom(f[5]): continue
            a, b, L = int(f[2]), int(f[3]), int(f[10])
            for x in byq[f[0]]:
                if a < x[5] and x[4] < b:
                    k += 1; iv[x].append((max(a, x[4]), min(b, x[5])))
                    if L > best.get(x, (0, 0))[0]: best[x] = (L, int(f[9]) / L)
        log(tr, label, paf, "lines", n, "same-chromosome records over runs", k)
        for x in mine: res[(x, label)] = (covered(iv[x]),) + best.get(x, (0, 0.0))
with open(sys.argv[2], "w") as o:
    o.write("transmission\trun_id\tcategory\tquery\tstart\tend\t" + "\t".join(f"{l}_same_chrom_bp\t{l}_longest_record_bp\t{l}_longest_record_identity" for l in ("raw", "filtered")) + "\n")
    for x in runs:
        o.write("\t".join(map(str, x)) + "\t" + "\t".join(f"{res[(x, l)][0]}\t{res[(x, l)][1]}\t{res[(x, l)][2]:.4f}" for l in ("raw", "filtered")) + "\n")
log("wrote", sys.argv[2])
