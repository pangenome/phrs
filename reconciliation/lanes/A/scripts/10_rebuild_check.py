#!/usr/bin/env python3
"""Lane A: check that the bridge's pub_bins_all matrix (HiC-Pro pairs + 50 kb balance weights)
is proportional to the stored published flank arm matrix, and summarise zero-contact pairs."""
import collections, csv, glob, gzip, itertools, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUTDIR = os.path.join(LANE, "tables")
MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
REPO = "/home/erikg/phrs"
STRIP = ("_MATERNAL", "_PATERNAL")
arm = lambda a: [a := a.replace(s, "") for s in STRIP][-1]
chrom = lambda a: a.rsplit("_", 1)[0]


def collapse(labs, M):
    arms = list(dict.fromkeys(arm(a) for a in labs)); ix = {a: i for i, a in enumerate(arms)}
    A = np.zeros((len(arms), len(arms))); N = np.zeros((len(arms), len(arms)), int)
    for i, x in enumerate(labs):
        for j, y in enumerate(labs):
            A[ix[arm(x)], ix[arm(y)]] += M[i, j]; N[ix[arm(x)], ix[arm(y)]] += 1
    return arms, A / N


rows = []
Drows = list(csv.reader(open(f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"), delimiter="\t"))
cols = [c for c in Drows[0] if c]
D = {(r[0], c): float(v) for r in Drows[1:] for c, v in zip(cols, r[1:])}
for G in ("CHM13", "HG002"):
    p = glob.glob(f"{MOOSE}/pggb_final33/cascade_flank/flank_{G}_hic_50000/*_contact_matrix.tsv")[0]
    raw = list(csv.reader(open(p), delimiter="\t")); labs = [r[0] for r in raw[1:]]
    M = np.array([[float(x) for x in r[1:]] for r in raw[1:]])
    ao, Co = collapse(labs, M); Co = (Co + Co.T) / 2
    r = 50000
    W = list(csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/data_fb/{G}.windows.tsv"), delimiter="\t"))
    sizes = {l.rstrip("\n").split("\t")[0]: int(l.rstrip("\n").split("\t")[1])
             for l in open(f"{MOOSE}/HiC/{G}/chrom.sizes")}
    Wt = {}
    with gzip.open(f"{OUTDIR}/weights_{G}_{r}.tsv.gz", "rt") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            Wt[(x["chrom"], int(x["start"]))] = float(x["weight"]) if x["weight"] not in ("", "nan") else np.nan
    fl = {}
    for w in W:
        e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
        lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, sizes[c]))
        fl[w["end"]] = (c, lo, hi, {(c, s) for s in range((lo // r) * r, ((hi - 1) // r + 1) * r, r) if (c, s) in Wt})
    labels = [w["end"] for w in W]; ix = {a: i for i, a in enumerate(labels)}
    Aall = sorted({arm(a) for a in labels}); ai = {a: i for i, a in enumerate(Aall)}
    combos = np.zeros((len(Aall), len(Aall)), int)
    for i, a in enumerate(labels):
        for j, b in enumerate(labels):
            if i != j and arm(a) in ai and arm(b) in ai:
                combos[ai[arm(a)], ai[arm(b)]] += 1
    sz = {w["end"]: fl[w["end"]][2] - fl[w["end"]][1] for w in W}
    Mf = np.zeros((len(labels), len(labels)))
    with gzip.open(f"{MOOSE}/simhic_final33/flank_bridge/step3/pairs_flank_{G}.v3.tsv.gz", "rt") as f:
        for l in f:
            rd, e1, c1, p1, e2, c2, p2, mq1, mq2 = l.rstrip("\n").split("\t"); p1 = int(p1); p2 = int(p2)
            b1 = (c1, ((p1 - 1) // r) * r); b2 = (c2, ((p2 - 1) // r) * r)
            if b1 not in fl[e1][3] or b2 not in fl[e2][3]:
                continue
            w1 = Wt[b1]; w2 = Wt[b2]
            if np.isnan(w1) or np.isnan(w2):
                continue
            v = w1 * w2; i = ix[e1]; j = ix[e2]; Mf[i, j] += v; Mf[j, i] += v
    for i, a in enumerate(labels):
        for j, b in enumerate(labels):
            if i != j:
                Mf[i, j] /= (sz[a] + sz[b])
    Cb = np.zeros((len(Aall), len(Aall)))
    for i, a in enumerate(labels):
        for j, b in enumerate(labels):
            Cb[ai[arm(a)], ai[arm(b)]] += Mf[i, j]
    Cb /= np.maximum(combos, 1)
    ratios = []
    for i in range(len(ao)):
        for j in range(i + 1, len(ao)):
            a, b = ao[i], ao[j]
            if Co[i, j] > 0 and Cb[ai[a], ai[b]] > 0:
                ratios.append(Cb[ai[a], ai[b]] / Co[i, j])
    pairs = [(i, j) for i, j in itertools.combinations(range(len(ao)), 2) if chrom(ao[i]) != chrom(ao[j])]
    zeros = [(i, j) for i, j in pairs if Co[i, j] == 0]
    zarms = [ao[i] for i in range(len(ao)) if sum(Co[i][j] for j in range(len(ao)) if j != i and chrom(ao[j]) != chrom(ao[i])) == 0]
    szsim = [1 - D[(ao[i], ao[j])] for i, j in zeros]
    snz = [1 - D[(ao[i], ao[j])] for i, j in pairs if Co[i, j] > 0]
    rows.append(dict(genome=G, n_shared_nonzero=len(ratios), ratio_median=float(np.median(ratios)),
                     ratio_min=float(np.min(ratios)), ratio_max=float(np.max(ratios)),
                     rel_dev=float((max(ratios) - min(ratios)) / np.median(ratios)),
                     n_inter_pairs=len(pairs), n_zero_inter_pairs=len(zeros),
                     zero_arms=";".join(zarms), mean_sim_zero=float(np.mean(szsim)),
                     mean_sim_nonzero=float(np.mean(snz))))
    print(rows[-1])
hdr = list(rows[0].keys())
with open(f"{OUTDIR}/rebuild_and_zeros_check.tsv", "w") as f:
    f.write("\t".join(hdr) + "\n")
    for r in rows:
        f.write("\t".join(str(r[k]) for k in hdr) + "\n")
