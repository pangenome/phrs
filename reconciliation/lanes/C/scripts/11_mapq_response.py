#!/usr/bin/env python3
"""Real exact-window MAPQ filter response (50 kb weights, all arms and clean arms) and comparison with the
contact-free simulation MAPQ response (sim_exact_aggregate.tsv).
Output: tables/mapq_response_real_vs_sim.tsv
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
MQ = (("all", 0), (">=1", 1), (">=2", 2), (">=3", 3), (">=5", 5), (">=10", 10))

real_rows = []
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
        flank[w["end"]] = (c, lo, hi, bs)
    sizes = {w["end"]: flank[w["end"]][2] - flank[w["end"]][1] for w in W}
    P = []
    for l in gzip.open(f"{FB}/step3/pairs_flank_{G}.v3.tsv.gz", "rt"):
        f = l.rstrip("\n").split("\t"); rd_, e1, c1, p1, e2, c2, p2, mq1, mq2 = f
        if e1 not in flank or e2 not in flank: continue
        p1i, p2i = int(p1), int(p2)
        b1 = (c1, ((p1i - 1) // R) * R); b2 = (c2, ((p2i - 1) // R) * R)
        if b1 not in flank[e1][3] or b2 not in flank[e2][3]: continue
        inside = flank[e1][1] <= p1i < flank[e1][2] and flank[e2][1] <= p2i < flank[e2][2]
        P.append((rd_, e1, e2, b1, b2, min(int(mq1), int(mq2)), inside))
    for armset in (0, 3):
        A = [a for a in sorted({arm(a) for a in labels}) if a in KNOWN and (armset == 0 or a not in EXM[G])]
        ai = {a: i for i, a in enumerate(A)}
        combos = np.zeros((len(A), len(A)), int)
        for i, a in enumerate(labels):
            for j, b in enumerate(labels):
                if i != j and arm(a) in ai and arm(b) in ai: combos[ai[arm(a)], ai[arm(b)]] += 1
        pairs = [(i, j) for i, j in itertools.combinations(range(len(A)), 2)
                 if chrom(A[i]) != chrom(A[j]) and (A[i], A[j]) in D]
        II = np.array([i for i, j in pairs]); JJ = np.array([j for i, j in pairs])
        sim = np.array([1.0 - D[(A[i], A[j])] for i, j in pairs])
        karm = np.array([arm(p[1]) in ai and arm(p[2]) in ai and arm(p[1]) != arm(p[2]) and chrom(arm(p[1])) != chrom(arm(p[2])) for p in P])
        w1 = np.array([Wt[p[3]] for p in P], float); w2 = np.array([Wt[p[4]] for p in P], float)
        inside = np.array([p[6] for p in P]); mq = np.array([p[5] for p in P])
        L1 = np.array([labels.index(p[1]) for p in P]); L2 = np.array([labels.index(p[2]) for p in P])
        for mn, th in MQ:
            mask = inside & karm & (mq >= th) & ~np.isnan(w1) & ~np.isnan(w2)
            M = np.zeros((len(labels), len(labels)))
            for k in np.nonzero(mask)[0]:
                v = w1[k] * w2[k]; i, j = L1[k], L2[k]; M[i, j] += v; M[j, i] += v
            for i, a in enumerate(labels):
                for j, b in enumerate(labels):
                    if i != j: M[i, j] /= (sizes[a] + sizes[b])
            C = np.zeros((len(A), len(A)))
            for i, a in enumerate(labels):
                if arm(a) not in ai: continue
                for j, b in enumerate(labels):
                    if arm(b) in ai: C[ai[arm(a)], ai[arm(b)]] += M[i, j]
            C = C / np.maximum(combos, 1)
            c = C[II, JJ]
            rho = spearmanr(sim, c)[0] if np.std(c) > 0 else np.nan
            real_rows.append(dict(genome=G, armset=armset, mapq=mn, real_pairs_weight=int(mask.sum()),
                                  real_rho=rho))

agg = list(csv.DictReader(open(f"{OUT}/sim_exact_aggregate.tsv"), delimiter="\t"))
out = []
for r in real_rows:
    s = next((x for x in agg if x["genome"] == r["genome"] and x["armset"] == str(r["armset"]) and x["mapq"] == r["mapq"]), None)
    out.append(dict(r, sim_pairs_weight_mean=float(s["pairs_weight_mean"]) if s else np.nan,
                    sim_rho_mean=float(s["rho_mean"]) if s else np.nan,
                    sim_rho_sd=float(s["rho_sd"]) if s else np.nan,
                    real_to_sim_weight_ratio=(r["real_pairs_weight"] / float(s["pairs_weight_mean"]) if s and float(s["pairs_weight_mean"]) > 0 else np.nan)))
with open(f"{OUT}/mapq_response_real_vs_sim.tsv", "w") as o:
    H = list(out[0].keys()); o.write("\t".join(H) + "\n")
    for r in out: o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
print(open(f"{OUT}/mapq_response_real_vs_sim.tsv").read())
