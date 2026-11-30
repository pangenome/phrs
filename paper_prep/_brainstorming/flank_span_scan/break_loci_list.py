#!/usr/bin/env python3
"""List of regions for the read-alignment check: every flank in a recurrent break cluster (>= 3 flanks of one arm with ONT breaks starting within 15 kb of each other,
within 500 kb of the telomere) plus up to 10 control flanks of the same arm with no ONT break anywhere, same distance window.
usage: break_loci_list.py OUT_TSV   columns: cluster, role (break|control), flank, contig, lo, hi (1-based contig positions of the window), d, len"""
import csv, re, random, collections, sys
NAME = re.compile(r"^([^#]+#[^#]+)#([^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$")
arm = lambda n: (lambda m: m.group(5)[3:] + m.group(6)[0])(NAME.match(n))
R = list(csv.DictReader(open("breaks_within500kb.tsv"), delimiter="\t"))
allr = list(csv.DictReader(open("ont_all.tsv"), delimiter="\t")); by = collections.defaultdict(list)
for r in R: by[arm(r["flank"])].append(r)
clean = collections.defaultdict(list)
for r in allr:
    if r["breaks"] == "0": clean[arm(r["flank"])].append(r["flank"])
def win(nm, d, l):  # contig 1-based window of the break: distance d from the telomere to the near edge, length l
    m = NAME.match(nm); fa, fb, p = int(m.group(3)), int(m.group(4)), m.group(6)
    return (m.group(1) + "#" + m.group(2), (fa + d, fa + d + l - 1) if p == "parm" else (fb - d - l + 1, fb - d))
random.seed(20261130); out = []; cid = 0
for a, L in sorted(by.items()):
    L.sort(key=lambda r: int(r["start"])); cl = [[L[0]]]
    for r in L[1:]:
        if int(r["start"]) - int(cl[-1][-1]["start"]) <= 15000: cl[-1].append(r)
        else: cl.append([r])
    for c in cl:
        if len(c) < 3: continue
        cid += 1; name = f"{a}_{int(c[0]['start']) // 1000}-{int(c[-1]['start']) // 1000}kb"
        for r in c:
            s, l = int(r["start"]), int(r["len"]); ctg, (lo, hi) = win(r["flank"], s, l); out.append((name, "break", r["flank"], ctg, lo, hi, s, l))
        ds = sorted(int(r["start"]) for r in c); d0 = ds[len(ds) // 2]; l0 = sorted(int(r["len"]) for r in c)[len(c) // 2]
        pool = [n for n in clean[a] if n.split("#")[0] not in {r["flank"].split("#")[0] for r in c}]
        for n in random.sample(pool, min(10, len(pool))):
            ctg, (lo, hi) = win(n, d0, l0); out.append((name, "control", n, ctg, lo, hi, d0, l0))
with open(sys.argv[1], "w") as o:
    o.write("cluster\trole\tflank\tcontig\tlo\thi\td\tlen\n"); [o.write("\t".join(map(str, x)) + "\n") for x in out]
print(cid, "clusters,", sum(x[1] == "break" for x in out), "break flanks,", sum(x[1] == "control" for x in out), "controls", file=sys.stderr)
