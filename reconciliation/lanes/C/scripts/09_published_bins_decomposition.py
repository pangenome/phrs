#!/usr/bin/env python3
"""Decompose the published-bin flank matrix (the 50 kb bins returned by cooler fetch for a 100 kb flank) into
mate classes relative to the exact 100 kb flank window: in (inside exact flank), phr (between flank edge and
PHR side within the fetched bins), far (centromere-ward overhang within the fetched 100 kb grid).
Recomputes the weight shares (side_shares.tsv) and the Mantel rho of each class subset.
Outputs: tables/published_bins_decomposition.tsv
"""
import collections, csv, gzip, itertools
import numpy as np
from scipy.stats import spearmanr

REPO = "/home/erikg/phrs"; SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"; FB = f"{SIM}/flank_bridge"
OUT = f"{REPO}/reconciliation/lanes/C/tables"
DIST = f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
rowsd = list(csv.reader(open(DIST), delimiter="\t")); cols = [c for c in rowsd[0] if c]
D = {(x[0], c): float(v) for x in rowsd[1:] for c, v in zip(cols, x[1:])}
KNOWN = {x[0] for x in rowsd[1:]}
arm = lambda a: a.replace("_MATERNAL", "").replace("_PATERNAL", "")
chrom = lambda a: a.rsplit("_", 1)[0]
R = 50000
EXM = collections.defaultdict(set)
for x in csv.DictReader(open(f"{FB}/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1": EXM[x["genome"]].add(x["arm"])

rows_out = []
for G in ("CHM13", "HG002"):
    Wt = {}; size = collections.Counter()
    for l in gzip.open(f"{FB}/data_fb/{G}_50000_bins.tsv.gz", "rt"):
        f = l.rstrip("\n").split("\t")
        if f[0] == "chrom": continue
        Wt[(f[0], int(f[1]))] = float(f[3]) if f[3] not in ("", "nan", "NaN") else np.nan
        size[f[0]] = max(size[f[0]], int(f[1]) + R)
    W = list(csv.DictReader(open(f"{FB}/data_fb/{G}.windows.tsv"), delimiter="\t"))
    labels = [w["end"] for w in W]
    flank = {}
    for w in W:
        e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
        lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, size[c]))
        bs = {(c, s) for s in range((lo // R) * R, ((hi - 1) // R + 1) * R, R) if (c, s) in Wt}
        flank[w["end"]] = (c, lo, hi, q, bs)
    # read pairs in pub bins
    P = []
    for l in gzip.open(f"{FB}/step3/pairs_flank_{G}.v3.tsv.gz", "rt"):
        f = l.rstrip("\n").split("\t")
        rd_, e1, c1, p1, e2, c2, p2, mq1, mq2 = f
        if e1 not in flank or e2 not in flank: continue
        p1i, p2i = int(p1), int(p2)
        b1 = (c1, ((p1i - 1) // R) * R); b2 = (c2, ((p2i - 1) // R) * R)
        if b1 not in flank[e1][4] or b2 not in flank[e2][4]: continue
        def cls(e, p):
            c, lo, hi, q, bs = flank[e]
            if lo <= p < hi: return "in"
            return "phr" if ((q and p >= hi) or (not q and p < lo)) else "far"
        k1 = cls(e1, p1i); k2 = cls(e2, p2i)
        P.append((rd_, e1, e2, b1, b2, min(int(mq1), int(mq2)), k1, k2))
    # arm sets
    for armset in (0, 3):
        if armset == 3:
            A = [a for a in sorted({arm(a) for a in labels}) if a in KNOWN and a not in EXM[G]]
        else:
            A = [a for a in sorted({arm(a) for a in labels}) if a in KNOWN]
        ai = {a: i for i, a in enumerate(A)}; nc = len(A)
        combos = np.zeros((nc, nc), int)
        for i, a in enumerate(labels):
            for j, b in enumerate(labels):
                if i != j and arm(a) in ai and arm(b) in ai: combos[ai[arm(a)], ai[arm(b)]] += 1
        sz = {w["end"]: flank[w["end"]][2] - flank[w["end"]][1] for w in W}
        L = {e: i for i, e in enumerate(labels)}
        pairs = [(i, j) for i, j in itertools.combinations(range(nc), 2)
                 if chrom(A[i]) != chrom(A[j]) and (A[i], A[j]) in D]
        II = np.array([i for i, j in pairs]); JJ = np.array([j for i, j in pairs])
        sim = np.array([1.0 - D[(A[i], A[j])] for i, j in pairs])
        karm = np.array([arm(p[1]) in ai and arm(p[2]) in ai and arm(p[1]) != arm(p[2]) and chrom(arm(p[1])) != chrom(arm(p[2])) for p in P])
        w1 = np.array([Wt[p[3]] for p in P], float); w2 = np.array([Wt[p[4]] for p in P], float)
        wfin = ~(np.isnan(w1) | np.isnan(w2))
        k1 = np.array([p[6] for p in P]); k2 = np.array([p[7] for p in P])
        L1 = np.array([L[p[1]] for p in P]); L2 = np.array([L[p[2]] for p in P])

        def mat(mask):
            M = np.zeros((len(labels), len(labels)))
            for k in np.nonzero(mask & karm & wfin)[0]:
                v = w1[k] * w2[k]; i, j = L1[k], L2[k]
                M[i, j] += v; M[j, i] += v
            for i, a in enumerate(labels):
                for j, b in enumerate(labels):
                    if i != j: M[i, j] /= (sz[a] + sz[b])
            C = np.zeros((nc, nc))
            for i, a in enumerate(labels):
                if arm(a) not in ai: continue
                for j, b in enumerate(labels):
                    if arm(b) in ai: C[ai[arm(a)], ai[arm(b)]] += M[i, j]
            return C / np.maximum(combos, 1)

        def addrow(step, mask, extra=None):
            C = mat(mask); c = C[II, JJ]
            rho = spearmanr(sim, c)[0] if np.std(c) > 0 else np.nan
            wt = float((w1 * w2)[mask & karm & wfin].sum())
            n_pairs = int((mask & karm & wfin).sum())
            row = dict(genome=G, armset=armset, subset=step, n_pairs_weight=n_pairs, total_weight=wt,
                       share_of_published_weight=np.nan, rho=rho)
            if extra: row.update(extra)
            rows_out.append(row)
            return wt

        both_cat = np.array([f"{a}+{b}" if a <= b else f"{b}+{a}" for a, b in zip(k1, k2)])
        tot_w = addrow("published_bins_all", np.ones(len(P), bool))
        # set shares
        share_cats = collections.defaultdict(float)
        for k in np.nonzero(karm & wfin)[0]:
            share_cats[both_cat[k]] += w1[k] * w2[k]
        idx = len(rows_out) - 1
        for cat, val in share_cats.items():
            rows_out.append(dict(genome=G, armset=armset, subset="share:" + cat, n_pairs_weight=0,
                                 total_weight=val, share_of_published_weight=100 * val / tot_w, rho=np.nan))
        rows_out[idx]["share_of_published_weight"] = 100.0
        for name, mask in [
            ("in_in", (k1 == "in") & (k2 == "in")),
            ("in_in_clean_equivalent", (k1 == "in") & (k2 == "in")),
            ("phr_side_any", (k1 == "phr") | (k2 == "phr")),
            ("phr_phr", (k1 == "phr") & (k2 == "phr")),
            ("phr_in", ((k1 == "phr") & (k2 == "in")) | ((k2 == "phr") & (k1 == "in"))),
            ("far_any", (k1 == "far") | (k2 == "far")),
            ("far_in", ((k1 == "far") & (k2 == "in")) | ((k2 == "far") & (k1 == "in"))),
            ("far_far", (k1 == "far") & (k2 == "far")),
            ("in_any", (k1 == "in") | (k2 == "in")),
        ]:
            if name == "in_in_clean_equivalent": continue
            addrow(name, mask)

with open(f"{OUT}/published_bins_decomposition.tsv", "w") as o:
    H = ["genome", "armset", "subset", "n_pairs_weight", "total_weight", "share_of_published_weight", "rho"]
    o.write("\t".join(H) + "\n")
    for r in rows_out:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
for r in rows_out:
    if r["armset"] == 0: print(r)
