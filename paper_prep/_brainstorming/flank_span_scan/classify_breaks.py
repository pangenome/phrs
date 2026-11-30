#!/usr/bin/env python3
"""Classify the ONT read-span breaks that start within 500 kb of the telomere (one row per flank, its first such break).
usage: classify_breaks.py OUT_TSV   (inputs fixed: ont_all.tsv hifi_all.tsv ks5mb_bins.tsv, paper PHR call, flank_joins_read_check.tsv)
columns: flank, in112 verdict, break start/len (bp from the telomere), ONT coverage telomere/far side, HiFi overlap, N bp and telomere/TAR1 bp inside the break +-2 kb,
KaryoScope chromosome label 20 kb before and 20 kb after the break (majority, own chromosome = 'own'), label_switch (before != after, labels not novel/unannotated),
paper PHR length and whether it crosses the break start."""
import csv, re, sys, collections
NAME = re.compile(r"^([^#]+#[^#]+)#([^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$")
key = lambda n: (lambda m: (m.group(2), m.group(5), m.group(6)))(NAME.match(n))
K = "breaks(dist_from_telomere:len:cov_telomere_side/cov_far_side)"
def load(p):
    d = {}
    for r in csv.DictReader(open(p), delimiter="\t"):
        d[r["flank"]] = [] if r[K] == "." else [tuple(int(v) for v in re.split("[:/]", x)) for x in r[K].split(",")]
    return d
O, H = load("ont_all.tsv"), load("hifi_all.tsv")
chk = {key(r["flank"]): r["verdict"] for r in csv.DictReader(open("/home/guarracino/git/phrs/scripts/phr-detection/flank_joins_read_check.tsv"), delimiter="\t")}
phr = {}
for r in csv.DictReader(open("/tmp/claude-1000/-home-guarracino-git-phrs/10a78b53-e665-437f-b84e-0f2b23360d2a/scratchpad/allphr/all-vs-all.1Mb.p95.id95.len.tsv"), delimiter="\t"):
    phr[key(r["seq"])] = 0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])
bins = collections.defaultdict(list)
for r in csv.DictReader(open("ks5mb_bins.tsv"), delimiter="\t"): bins[r["flank"]].append((r["kind"], int(r["start"]), int(r["len"]), r["label"]))
def maj(nm, a, z):
    c = collections.Counter()
    for k, s, n, lab in bins[nm]:
        if k == "chr":
            o = min(z, s + n) - max(a, s)
            if o > 0: c[lab] += o
    return c.most_common(1)[0][0] if c else "none"
def cov(nm, kind, a, z): return sum(max(0, min(z, s + n) - max(a, s)) for k, s, n, _ in bins[nm] if k == kind)
ov = lambda x, y: x[0] < y[0] + y[1] and y[0] < x[0] + x[1]
rows = []
for nm in sorted(O):
    b = [x for x in O[nm] if x[0] < 500000]
    if not b: continue
    s, l, ct, cf = b[0]; k = key(nm); own = NAME.match(nm).group(5)
    pre, post = maj(nm, max(0, s - 20000), s), maj(nm, s + l, s + l + 20000)
    f = lambda x: "own" if x == own else x
    sw = pre != post and "novel" not in (pre, post) and "none" not in (pre, post)
    P = phr.get(k, -1)
    rows.append([nm, chk.get(k, "new"), s, l, ct, cf, int(any(ov((s, l), h) for h in H.get(nm, []))) if nm in H else "NA",
                 cov(nm, "N", s - 2000, s + l + 2000), cov(nm, "TEL", s - 2000, s + l + 2000), cov(nm, "TAR1", s - 2000, s + l + 2000), f(pre), f(post), int(sw), P, int(P > s)])
H_ = "flank in112 start len cov_tel cov_far hifi_ovl N_bp TEL_bp TAR1_bp lab_before lab_after switch phr phr_crosses".split()
with open(sys.argv[1], "w") as o:
    o.write("\t".join(H_) + "\n"); [o.write("\t".join(map(str, r)) + "\n") for r in rows]
print(len(rows), "flanks", file=sys.stderr)
