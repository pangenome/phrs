#!/usr/bin/env python3
"""Cross-arm affinity per PHR sequence (Module 2 of analyze-within-arm-heterogeneity.R, arm level), read straight from the
odgi similarity table instead of the 15,668 x 15,668 distance RDS.
Distance = 1 - jaccard.similarity, pairs absent from the table = 1 (the RDS was initialised to 1.0). For each multi-arm
arm-level community and each sequence on one of its arms: mean distance to the other sequences of its own arm, mean
distance to the sequences of each other arm of the community, nearest other arm = the smallest mean (first in community
arm order on ties, as the R loop), affinity = own / max(nearest, 1e-6), and the sequence is cross-arm when affinity > 1.0.
Output: every sequence of a multi-arm community with its affinity (column cross = 1 when > 1.0), sample = text before the
first '#'.
EXCLUDE (optional, comma-separated samples) removes those samples' sequences before any distance is read.
usage: cross_arm_affinity.py SIMILARITY_TSV_GZ ARM_COMMUNITIES_TSV OUT_TSV [EXCLUDE]"""
import collections, gzip, math, re, sys, time
from array import array

sim, comm_path, out = sys.argv[1:4]; excl = set(sys.argv[4].split(",")) if len(sys.argv) > 4 else set()
log = lambda *m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *m, file=sys.stderr, flush=True)
log(f"inputs: similarity {sim}, communities {comm_path}, out {out}, excluded samples {sorted(excl)}")
arm_comm, comm_arms = {}, collections.defaultdict(list)
for l in open(comm_path).read().splitlines()[1:]:
    a, c = l.split("\t"); a = re.sub(r"_(p|q)$", r"_\1arm", a); arm_comm[a] = c; comm_arms[c].append(a)
multi = {c: a for c, a in comm_arms.items() if len(a) >= 2}
log(f"{len(arm_comm)} arms in {len(comm_arms)} communities, {len(multi)} multi-arm: " + "; ".join(f"{c} {','.join(a)}" for c, a in multi.items()))
pat = re.compile(r"_(chr[^_]+)_(parm|qarm)$")
def arm_of(n):
    m = pat.search(n)
    if not m: sys.exit(f"FATAL no arm in sequence name {n}")
    return m.group(1) + "_" + m.group(2)

# pass 1: names in first-appearance order (the RDS row order is the pivot order of group.a)
t0 = time.time(); names, seen, rows = [], set(), 0
with gzip.open(sim, "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ia, ib, ij = hdr.index("group.a"), hdr.index("group.b"), hdr.index("jaccard.similarity")
    for l in f:
        a = l.split("\t", 1)[0]; rows += 1
        if a not in seen: seen.add(a); names.append(a)
log(f"pass 1: {rows:,} rows, {len(names)} sequences in group.a ({time.time() - t0:.0f} s)")
if excl:
    n0 = len(names); names = [n for n in names if n.split("#")[0] not in excl]
    if n0 - len(names) == 0: sys.exit(f"FATAL no sequence of {sorted(excl)} in group.a")
    log(f"excluded {n0 - len(names)} sequences of {sorted(excl)}: {len(names)} left")
idx = {}
for n in names:
    c = arm_comm.get(arm_of(n))
    if c in multi: idx[n] = (c, None)
members = collections.defaultdict(list)
for n in names:
    if n in idx: members[idx[n][0]].append(n)
pos = {n: (c, i) for c, L in members.items() for i, n in enumerate(L)}
D = {c: [array('d', [1.0]) * len(L) for _ in L] for c, L in members.items()}
for c, L in members.items():
    for i in range(len(L)): D[c][i][i] = 0.0
log("sequences per multi-arm community: " + ", ".join(f"{c} {len(L)}" for c, L in members.items()))

# pass 2: fill within-community distances
t0 = time.time(); kept = asym = 0; filled = {}
with gzip.open(sim, "rt") as f:
    f.readline()
    for l in f:
        x = l.split("\t", ij + 1); pa = pos.get(x[ia]); pb = pos.get(x[ib])
        if pa is None or pb is None or pa[0] != pb[0] or pa[1] == pb[1]: continue
        d = 1.0 - float(x[ij]); k = (pa[0], min(pa[1], pb[1]), max(pa[1], pb[1]))
        if k in filled:
            if filled[k] != d: asym += 1
            continue
        filled[k] = d; D[pa[0]][pa[1]][pb[1]] = d; D[pa[0]][pb[1]][pa[1]] = d; kept += 1
log(f"pass 2: {kept:,} within-community unordered pairs filled, {asym} pairs with a different value in the reverse row (first value kept) ({time.time() - t0:.0f} s)")
expected = sum(len(L) * (len(L) - 1) // 2 for L in members.values())
log(f"within-community pairs expected {expected:,}, filled {kept:,}, absent (distance 1) {expected - kept:,}")

n_cross = 0
with open(out, "w") as o:
    o.write("sequence\tcommunity\town_arm\taffinity_arm\tmean_dist_own_arm\tmean_dist_affinity_arm\tcross_arm_affinity\tcross\tsample\n")
    for c, L in members.items():
        arms = [arm_of(n) for n in L]; M = D[c]; by = collections.defaultdict(list)
        for j, a in enumerate(arms): by[a].append(j)
        for i, n in enumerate(L):
            own = [j for j in by[arms[i]] if j != i]
            if not own: continue
            row = M[i]; mo = math.fsum(row[j] for j in own) / len(own); best, bd = None, math.inf
            for a in multi[c]:
                if a == arms[i]: continue
                oi = by.get(a, [])
                if not oi: continue
                m = math.fsum(row[j] for j in oi) / len(oi)
                if m < bd: bd, best = m, a
            aff = mo / max(bd, 1e-6); cr = int(aff > 1.0); n_cross += cr
            o.write(f"{n}\t{c}\t{arms[i]}\t{best}\t{mo!r}\t{bd!r}\t{aff!r}\t{cr}\t{n.split('#')[0]}\n")
log(f"sequences scored {len(pos)}, cross-arm (affinity > 1.0) {n_cross}")
log("done")
