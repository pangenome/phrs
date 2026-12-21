#!/usr/bin/env python3
"""Per target sequence: how much of the 20 kb tract its minimap2/wfmash records cover, and their substitutions per aligned non-indel base (d_sub, as ED4d).
usage: tract_scan.py TARGETS.txt OUT.tsv LABEL=PAF[.gz]:query|target ...   (query|target = the side of the PAF where the tract is). Every target gets a row."""
import collections, gzip, re, sys, time
T = [l.split()[0] for l in open(sys.argv[1])]; out = open(sys.argv[2], "w"); out.write("aligner\ttarget\tarm\trecords\ttract_bp_covered\tmatches\tmismatches\td_sub\tbest_record_tract_bp\tbest_record_d_sub\n")
C = re.compile(r"(\d+)([=XID])")
for x in sys.argv[3:]:
    lab, rest = x.split("=", 1); paf, side = rest.rsplit(":", 1); R = collections.defaultdict(list); n = 0
    for l in (gzip.open if paf.endswith(".gz") else open)(paf, "rt"):
        f = l.rstrip("\n").split("\t"); n += 1; cg = next(v[5:] for v in f[12:] if v.startswith("cg:Z:"))
        if "M" in cg: sys.exit(f"ERROR M in CIGAR of {paf}")
        c = collections.Counter()
        for k, o in C.findall(cg): c[o] += int(k)
        name, s, e = (f[5], int(f[2]), int(f[3])) if side == "query" else (f[0], int(f[7]), int(f[8]))
        R[name].append((s, e, c["="], c["X"]))
    miss = set(R) - set(T)
    if miss: sys.exit(f"ERROR {len(miss)} targets of {paf} not in the list")
    for t in T:
        r = R.get(t, []); cov = set()
        for s, e, _, _ in r: cov.update(range(s, e))
        m, X = sum(v[2] for v in r), sum(v[3] for v in r); b = max(r, key=lambda v: v[2], default=None); arm = "_".join(t.split("_")[-2:]) if re.search(r"_[pq]arm$", t) else "pedigree"
        out.write("\t".join(map(str, (lab, t, arm, len(r), len(cov), m, X, f"{X/(m+X):.6f}" if m else "NA", b[1] - b[0] if b else 0, f"{b[3]/(b[2]+b[3]):.6f}" if b else "NA"))) + "\n")
    print(f"{time.strftime('%F %T %Z')} {lab}: {n} records, {len(R)} of {len(T)} targets hit", flush=True)
