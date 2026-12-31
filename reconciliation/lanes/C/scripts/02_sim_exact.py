#!/usr/bin/env python3
"""Recompute the exact-100kb-window flank Mantel for one contact-free Hi-C simulation (one genome, one seed)
from its sim.allValidPairs, including MAPQ thresholds and truth-based false counts.
Independent reimplementation of the relevant parts of flank_bridge/scripts/fb_exact_more.py.
usage: 02_sim_exact.py GENOME SEED [SIMDIR]
Outputs:
  tables/sim_exact_series/<GENOME>.<SEED>.tsv
  tables/sim_armpairs/<GENOME>.<SEED>.tsv
"""
import collections, csv, gzip, itertools, os, sys
import numpy as np
from scipy.stats import spearmanr

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
FB = f"{SIM}/flank_bridge"
OUT = f"{REPO}/reconciliation/lanes/C/tables"
G, SD = sys.argv[1], sys.argv[2]
SIMDIR = sys.argv[3] if len(sys.argv) > 3 else f"{FB}/step2b/{G}.{SD}"
RES = 50000
DIST = f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
rowsd = list(csv.reader(open(DIST), delimiter="\t"))
cols = [c for c in rowsd[0] if c]
D = {(x[0], c): float(v) for x in rowsd[1:] for c, v in zip(cols, x[1:])}
KNOWN = {x[0] for x in rowsd[1:]}
arm = lambda a: a.replace("_MATERNAL", "").replace("_PATERNAL", "")
chrom = lambda a: a.rsplit("_", 1)[0]
DIST_ACRO = {"chr13_p", "chr14_p", "chr15_p", "chr21_p", "chr22_p"}

EXM = collections.defaultdict(set)
for x in csv.DictReader(open(f"{FB}/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1": EXM[x["genome"]].add(x["arm"])

Wt = {}; size = collections.Counter()
for l in gzip.open(f"{FB}/data_fb/{G}_50000_bins.tsv.gz", "rt"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "chrom": continue
    Wt[(f[0], int(f[1]))] = float(f[3]) if f[3] not in ("", "nan", "NaN") else np.nan
    size[f[0]] = max(size[f[0]], int(f[1]) + RES)
W = list(csv.DictReader(open(f"{FB}/data_fb/{G}.windows.tsv"), delimiter="\t"))
labels = [w["end"] for w in W]
flank = {}
for w in W:
    e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
    lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, size[c]))
    flank[w["end"]] = (c, lo, hi, e)
bycontig = collections.defaultdict(list)
for e, (c, lo, hi, edge) in flank.items(): bycontig[c].append((lo, hi, e))
sz = {e: hi - lo for e, (c, lo, hi, edge) in flank.items()}

# domains for truth
domwin = collections.defaultdict(list)
for d in csv.DictReader(open(f"{SIM}/{G.lower()}_null.domains.tsv"), delimiter="\t"):
    c = d["chrom"]
    domwin[c] += [(int(d["phr_start"]), int(d["phr_end"]), d["end"]),
                  (int(d["flank_start"]), int(d["flank_end"]), d["end"])]
def true_end(c, p):
    for s0, e0, nm in domwin.get(c, []):
        if s0 <= p < e0: return nm
    return "."

# arm sets
A = {}
for armset in (0, 3):
    if armset == 3:
        A[armset] = [a for a in sorted({arm(a) for a in labels}) if a in KNOWN and a not in EXM[G]]
    else:
        A[armset] = [a for a in sorted({arm(a) for a in labels}) if a in KNOWN]
meta = {}
for armset, arms in A.items():
    ai = {a: i for i, a in enumerate(arms)}; nA = len(arms)
    combos = np.zeros((nA, nA), int)
    for i, e1 in enumerate(labels):
        for j, e2 in enumerate(labels):
            a, b = arm(e1), arm(e2)
            if i != j and a in ai and b in ai: combos[ai[a], ai[b]] += 1
    pairs = [(i, j) for i, j in itertools.combinations(range(nA), 2)
             if chrom(arms[i]) != chrom(arms[j]) and (arms[i], arms[j]) in D]
    II = np.array([i for i, j in pairs]); JJ = np.array([j for i, j in pairs])
    sim = np.array([1.0 - D[(arms[i], arms[j])] for i, j in pairs])
    pos = sim[sim > 0]; q2, q3 = np.quantile(pos, [.5, .75])
    cls_pair = np.where(sim > q3, 2, np.where(sim > q2, 1, 0))
    meta[armset] = dict(arms=arms, ai=ai, combos=combos, pairs=pairs, II=II, JJ=JJ, sim=sim,
                        clsmap={(i, j): cls_pair[t] for t, (i, j) in enumerate(pairs)})

MQ = (("all", 0), (">=1", 1), (">=2", 2), (">=3", 3), (">=5", 5), (">=10", 10), (">=20", 20))
M = {k: {armset: np.zeros((len(A[armset]), len(A[armset]))) for armset in (0, 3)} for k, _ in MQ}
RAW = {k: {armset: collections.Counter() for armset in (0, 3)} for k, _ in MQ}
NF = {armset: np.zeros(3, int) for armset in (0, 3)}
NT = {armset: np.zeros(3, int) for armset in (0, 3)}
NW = {k: {armset: 0 for armset in (0, 3)} for k, _ in MQ}
NP = {k: {armset: 0 for armset in (0, 3)} for k, _ in MQ}
NFW = {armset: np.zeros(3, int) for armset in (0, 3)}
NTW = {armset: np.zeros(3, int) for armset in (0, 3)}

avp = f"{SIMDIR}/sim.allValidPairs"
with open(avp) as f:
    for l in f:
        x = l.rstrip("\n").split("\t")
        if len(x) < 12: continue
        t = x[0].split(":")
        c1, p1, c2, p2 = x[1], int(x[2]), x[4], int(x[5])
        e1 = next((e for lo, hi, e in bycontig.get(c1, []) if lo <= p1 < hi), None)
        if e1 is None: continue
        e2 = next((e for lo, hi, e in bycontig.get(c2, []) if lo <= p2 < hi), None)
        if e2 is None: continue
        if chrom(arm(e1)) == chrom(arm(e2)): continue
        try: mq = min(int(x[10]), int(x[11]))
        except ValueError: mq = 0
        b1 = (c1, ((p1 - 1) // RES) * RES); b2 = (c2, ((p2 - 1) // RES) * RES)
        w1, w2 = Wt.get(b1, np.nan), Wt.get(b2, np.nan)
        wok = not (np.isnan(w1) or np.isnan(w2))
        a_, b_ = arm(e1), arm(e2)
        # truth
        te1 = true_end(t[1], int(t[2])) if len(t) >= 7 else "."
        te2 = true_end(t[4], int(t[5])) if len(t) >= 7 else "."
        fals = not ((e1 == te1 and e2 == te2) or (e1 == te2 and e2 == te1))
        for armset in (0, 3):
            ai = meta[armset]["ai"]
            if a_ not in ai or b_ not in ai: continue
            i, j = ai[a_], ai[b_]
            k = (i, j) if i < j else (j, i)
            cl = meta[armset]["clsmap"].get(k, -1)
            if cl >= 0:
                (NF if fals else NT)[armset][cl] += 1
        for armset in (0, 3):
            ai = meta[armset]["ai"]
            if a_ not in ai or b_ not in ai: continue
            i, j = ai[a_], ai[b_]
            k = (i, j) if i < j else (j, i)
            cl = meta[armset]["clsmap"].get(k, -1)
            if wok and cl >= 0:
                (NFW if fals else NTW)[armset][cl] += 1
            v = (w1 * w2 / (sz[e1] + sz[e2]) / max(meta[armset]["combos"][i, j], 1)) if wok else np.nan
            for mn, mth in MQ:
                if mq < mth: continue
                NP[mn][armset] += 1
                if wok:
                    NW[mn][armset] += 1
                    M[mn][armset][i, j] += v; M[mn][armset][j, i] += v
                RAW[mn][armset][k] += 1

rows = []
for armset in (0, 3):
    for mn, _ in MQ:
        mt = meta[armset]
        C = M[mn][armset]
        c = C[mt["II"], mt["JJ"]]
        rho = spearmanr(mt["sim"], c)[0] if np.std(c) > 0 else np.nan
        rows.append(dict(genome=G, seed=SD, armset=armset, mapq=mn, pairs=NP[mn][armset], pairs_weight=NW[mn][armset],
                         rho=rho, false_low=NFW[armset][0], false_third=NFW[armset][1], false_top=NFW[armset][2],
                         true_low=NTW[armset][0], true_third=NTW[armset][1], true_top=NTW[armset][2],
                         class_low=int(NF[armset][0]), class_third=int(NF[armset][1]), class_top=int(NF[armset][2])))
os.makedirs(f"{OUT}/sim_exact_series", exist_ok=True)
with open(f"{OUT}/sim_exact_series/{G}.{SD}.tsv", "w") as o:
    H = ["genome", "seed", "armset", "mapq", "pairs", "pairs_weight", "rho", "false_low", "false_third", "false_top",
         "true_low", "true_third", "true_top", "class_low", "class_third", "class_top"]
    o.write("\t".join(H) + "\n")
    for r in rows: o.write("\t".join(str(round(r[h], 6)) if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

os.makedirs(f"{OUT}/sim_armpairs", exist_ok=True)
with open(f"{OUT}/sim_armpairs/{G}.{SD}.tsv", "w") as o:
    o.write("genome\tseed\tarmset\tarm_a\tarm_b\traw_pairs\traw_mapq2\tweighted\tweighted_mapq2\n")
    for armset in (0, 3):
        arms = meta[armset]["arms"]
        for i in range(len(arms)):
            for j in range(i + 1, len(arms)):
                if chrom(arms[i]) == chrom(arms[j]) or (arms[i], arms[j]) not in D: continue
                k = (i, j)
                o.write(f"{G}\t{SD}\t{armset}\t{arms[i]}\t{arms[j]}\t{RAW['all'][armset][k]}\t{RAW['>=2'][armset][k]}\t"
                        f"{M['all'][armset][i, j]:.8g}\t{M['>=2'][armset][i, j]:.8g}\n")
print("done", G, SD, flush=True)
