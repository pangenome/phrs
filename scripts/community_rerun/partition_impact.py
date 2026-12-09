#!/usr/bin/env python3
"""Recompute community-dependent summaries under two arm-level partitions (e.g. the reported Leiden partition and the
754-of-1,000-seed partition), from tables that do not depend on the partition itself.
  mash   ARM_MASH_DIST   : CHM13 one-flank-per-arm `mash dist` (k 21, s 20000) -> within/between-community median distance,
                           ratio, and how many of the ten closest arm pairs are within-community (paper Methods, mash check)
  conv   ARM_TSV         : conversion_aggregate.py <out>.arm.tsv -> fraction of scored 2 kb bins converted per community
  share  CALLS LABELS    : PHR call table + sample superpopulation table -> PHRs per community per superpopulation
  onto   PROJECTION CLASS: ontology ARM_FUNCTIONAL_CLASS_PROJECTION.tsv -> copies of one functional class per community
usage: partition_impact.py MODE PART_A.tsv PART_B.tsv INPUT... (partition files: header, arm as chrN_p/chrN_q, community)"""
import collections, csv, re, statistics as st, sys, time
log = lambda *m: print(time.strftime("%F %T %Z"), *m, file=sys.stderr, flush=True)
mode, pa, pb, *inp = sys.argv[1:]
arm = lambda s: re.sub(r"_(p|q)arm$", r"_\1", re.search(r"(chr[0-9XY]+_(?:p|q)(?:arm)?)$", s).group(1))
def part(f):
    c = {l.split("\t")[0]: l.split("\t")[1].strip() for l in open(f).read().splitlines()[1:]}
    if not c: sys.exit(f"FATAL empty partition {f}")
    return c
P = {pa: part(pa), pb: part(pb)}
log(f"mode {mode}; partitions {pa} ({len(set(P[pa].values()))} communities), {pb} ({len(set(P[pb].values()))}); inputs {inp}")
if mode == "mash":
    d = {}
    for l in open(inp[0]):
        a, b, x = l.split("\t")[:3]; a, b = arm(a), arm(b)
        if a < b: d[(a, b)] = float(x)
    log(f"{len(d)} arm pairs"); top = sorted(d.items(), key=lambda kv: kv[1])[:10]
    for f, c in P.items():
        w = [x for (a, b), x in d.items() if a in c and b in c and c[a] == c[b]]
        bt = [x for (a, b), x in d.items() if a in c and b in c and c[a] != c[b]]
        print(f"{f}\twithin_pairs {len(w)}\twithin_median {st.median(w):.4f}\tbetween_pairs {len(bt)}\tbetween_median {st.median(bt):.4f}"
              f"\tratio {st.median(w) / st.median(bt):.3f}\ttop10_within {sum(c.get(a, 'x') == c.get(b, 'y') for (a, b), _ in top)}")
elif mode == "conv":
    rows = list(csv.DictReader(open(inp[0]), delimiter="\t"))
    for f, c in P.items():
        s, v, t = collections.Counter(), collections.Counter(), collections.Counter()
        for r in rows:
            k = c.get(arm(r["arm"]), "none"); s[k] += int(r["bins_scored"]); v[k] += int(r["bins_converted"]); t[k] += int(r["tracts_embedded"])
        print(f + "\t" + "\t".join(f"{k} {v[k] / s[k]:.4f} ({t[k]} tracts)" for k in sorted(s, key=lambda x: (len(x), x))))
elif mode == "share":
    lab = {r["sample"]: r["superpopulation"] for r in csv.DictReader(open(inp[1]), delimiter="\t")}; lab["CHM13"] = "CHM13"
    rows = [r for r in csv.DictReader(open(inp[0]), delimiter="\t") if r["region_start"] != "."]
    log(f"{len(rows)} PHRs")
    for f, c in P.items():
        n, tot = collections.Counter(), collections.Counter()
        for r in rows:
            sp = lab[r["seq"].split("#")[0]]; tot[sp] += 1; n[(sp, c.get(arm(r["seq"]), "none"))] += 1
        for k in sorted(set(c.values()), key=lambda x: (len(x), x)):
            print(f"{f}\t{k}\t" + "\t".join(f"{sp} {n[(sp, k)]}/{tot[sp]} {n[(sp, k)] / tot[sp]:.4f}" for sp in ("AFR", "AMR", "EAS", "EUR", "SAS")))
elif mode == "onto":
    rows = [r for r in csv.DictReader(open(inp[0]), delimiter="\t") if r["class_id"] == inp[1]]
    if not rows: sys.exit(f"FATAL no rows for class {inp[1]}")
    for f, c in P.items():
        n = collections.Counter()
        for r in rows: n[c.get(r["chrom_arm"], "none")] += int(r["class_unique_coordinate_copy_burden"])
        print(f"{f}\t{inp[1]}\t" + "\t".join(f"{k} {v}" for k, v in n.most_common()) + f"\ttotal {sum(n.values())}")
else: sys.exit(f"FATAL unknown mode {mode}")
log("done")
