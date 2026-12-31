#!/usr/bin/env python3
"""Lane A step 3a: verify the coordinate correction of the published flank matrix.

The published matrix sums the cooler bins that overlap the 100 kb flank window.  At 50 kb
three bins cover a 150 kb span around the 100 kb window (a bin overhangs the PHR edge and a
bin overhangs the telomere-ward side).  For each HiC-Pro read pair in the flank bin sets,
classify each mate's position relative to the exact 100 kb window:
  in   : lo <= pos < hi
  phr  : on the PHR side of the window (q: pos >= hi; p: pos < lo)
  far  : on the far (centromere-ward) side (q: pos < lo; p: pos >= hi)
Report weight shares (w1*w2, balance weights of the real map) per category, pair counts,
and the inter-chromosomal Mantel rho of (a) pairs with a PHR-side mate, (b) pairs with no
PHR-side mate, (c) exact-window pairs, using the bridge matrix normalisation.
"""
import collections, csv, gzip, itertools, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUTDIR = os.path.join(LANE, "tables")
MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
REPO = "/home/erikg/phrs"
STRIP = ("_MATERNAL", "_PATERNAL")


def arm(a):
    for s in STRIP:
        a = a.replace(s, "")
    return a


def chrom(a):
    return a.rsplit("_", 1)[0]


def spear(x, y):
    from scipy.stats import rankdata
    rx = rankdata(x); ry = rankdata(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    d = np.sqrt((rx * rx).sum() * (ry * ry).sum())
    return float((rx * ry).sum() / d) if d > 0 else np.nan


def run(G, r, armset=0):
    W = list(csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/data_fb/{G}.windows.tsv"), delimiter="\t"))
    sizes = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{MOOSE}/HiC/{G}/chrom.sizes")}
    Wt = {}
    with gzip.open(f"{OUTDIR}/weights_{G}_{r}.tsv.gz", "rt") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            Wt[(x["chrom"], int(x["start"]))] = float(x["weight"]) if x["weight"] not in ("", "nan") else np.nan
    fl = {}
    for w in W:
        e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
        lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, sizes[c]))
        fl[w["end"]] = (c, lo, hi, q)
    # arm set filter: 0 all, 3 clean (exclude 100% PHR flank arms), 4 clean and no Xq/Yq
    EXM = set()
    for x in csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
        if x["genome"] == G and x["excluded_100pct"] == "1":
            EXM.add(x["arm"])
    Aall = sorted({arm(w["end"]) for w in W})
    if armset == 0:
        ASEL = set(Aall)
    elif armset == 3:
        ASEL = {a for a in Aall if a not in EXM}
    elif armset == 4:
        ASEL = {a for a in Aall if a not in EXM and a not in ("chrX_q", "chrY_q")}
    else:
        raise ValueError(armset)
    P = []
    with gzip.open(f"{MOOSE}/simhic_final33/flank_bridge/step3/pairs_flank_{G}.v3.tsv.gz", "rt") as f:
        for l in f:
            rd_, e1, c1, p1, e2, c2, p2, mq1, mq2 = l.rstrip("\n").split("\t")
            p1 = int(p1); p2 = int(p2)
            b1 = (c1, ((p1 - 1) // r) * r); b2 = (c2, ((p2 - 1) // r) * r)
            def inwin(e, b):
                c, lo, hi, q = fl[e]
                return any(b == (c, s) for s in range((lo // r) * r, ((hi - 1) // r + 1) * r, r)) and b in Wt
            if not (inwin(e1, b1) and inwin(e2, b2)):
                continue
            P.append((rd_, e1, e2, b1, b2, p1, p2))

    def side_pos(e, p):
        c, lo, hi, q = fl[e]
        if lo <= p < hi:
            return "in"
        return ("phr" if p >= hi else "far") if q else ("phr" if p < lo else "far")

    asel_pair = np.array([arm(p[1]) in ASEL and arm(p[2]) in ASEL and chrom(arm(p[1])) != chrom(arm(p[2]))
                          for p in P])
    tot = 0.0
    cat = collections.Counter()
    cnt = collections.Counter()
    phr_pair = np.zeros(len(P), bool)
    in_pair = np.zeros(len(P), bool)
    wfin = np.zeros(len(P), bool)
    for k, (rd_, e1, e2, b1, b2, p1, p2) in enumerate(P):
        if not asel_pair[k]:
            continue
        w1 = Wt.get(b1, np.nan); w2 = Wt.get(b2, np.nan)
        if np.isnan(w1) or np.isnan(w2):
            continue
        wfin[k] = True
        v = w1 * w2; tot += v
        s1 = side_pos(e1, p1); s2 = side_pos(e2, p2)
        cat[tuple(sorted((s1, s2)))] += v
        cnt[tuple(sorted((s1, s2)))] += 1
        phr_pair[k] = (s1 == "phr" or s2 == "phr")
        in_pair[k] = (s1 == "in" and s2 == "in")
    # Mantel rho of subsets of the published-bin universe, bridge matrix normalisation
    labels = [w["end"] for w in W]
    ix = {a: i for i, a in enumerate(labels)}
    rowsd = list(csv.reader(open(f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"), delimiter="\t"))
    cols = [c for c in rowsd[0] if c]
    D = {(r_[0], c): float(v) for r_ in rowsd[1:] for c, v in zip(cols, r_[1:])}
    known = {r_[0] for r_ in rowsd[1:]}
    A = sorted({a for a in (arm(x) for x in labels) if a in known and a in ASEL})
    ai = {a: i for i, a in enumerate(A)}; nc = len(A)
    combos = np.zeros((nc, nc), int)
    for i, a in enumerate(labels):
        for j, b in enumerate(labels):
            if i != j and arm(a) in ai and arm(b) in ai:
                combos[ai[arm(a)], ai[arm(b)]] += 1
    sz = {w["end"]: fl[w["end"]][2] - fl[w["end"]][1] for w in W}
    L1 = np.array([ix[p[1]] for p in P]); L2 = np.array([ix[p[2]] for p in P])
    B1 = np.array([Wt[p[3]] for p in P], float); B2 = np.array([Wt[p[4]] for p in P], float)
    karm = asel_pair
    pairs = [(i, j) for i, j in itertools.combinations(range(nc), 2) if chrom(A[i]) != chrom(A[j])]
    II = np.array([i for i, j in pairs]); JJ = np.array([j for i, j in pairs])
    S = np.array([[1.0 - D[(A[i], A[j])] for j in range(nc)] for i in range(nc)])
    sim_pairs = S[II, JJ]

    def rho_of(mask):
        M = np.zeros((len(labels), len(labels)))
        for k in np.nonzero(mask & wfin & karm)[0]:
            v = B1[k] * B2[k]; i, j = L1[k], L2[k]
            M[i, j] += v; M[j, i] += v
        for i, a in enumerate(labels):
            for j, b in enumerate(labels):
                if i != j:
                    M[i, j] /= (sz[a] + sz[b])
        C = np.zeros((nc, nc))
        for i, a in enumerate(labels):
            if arm(a) not in ai:
                continue
            for j, b in enumerate(labels):
                if arm(b) in ai:
                    C[ai[arm(a)], ai[arm(b)]] += M[i, j]
        C /= np.maximum(combos, 1)
        c = C[II, JJ]
        return spear(sim_pairs, c), int((c > 0).sum()), float(np.nansum(c))

    allmask = np.ones(len(P), bool)
    r_all = rho_of(allmask)
    r_phr = rho_of(phr_pair)
    r_nonphr = rho_of(~phr_pair)
    r_in = rho_of(in_pair)
    out = dict(genome=G, res=r, armset=armset, total_weight=tot,
               in_in_pct=100 * cat[("in", "in")] / tot, far_in_pct=100 * cat[("far", "in")] / tot,
               far_far_pct=100 * cat[("far", "far")] / tot, phr_in_pct=100 * cat[("in", "phr")] / tot,
               phr_phr_pct=100 * cat[("phr", "phr")] / tot, phr_far_pct=100 * cat[("far", "phr")] / tot,
               phr_side_pct=100 * sum(v for k, v in cat.items() if "phr" in k) / tot,
               n_pairs_finite=int(wfin.sum()), n_pairs_phr_side=int((wfin & phr_pair).sum()),
               n_pairs_no_phr_side=int((wfin & ~phr_pair).sum()), n_pairs_in_in=int((wfin & in_pair).sum()),
               rho_all=r_all[0], nz_all=r_all[1], rho_phr_side=r_phr[0], nz_phr=r_phr[1],
               rho_no_phr_side=r_nonphr[0], nz_no_phr=r_nonphr[1], rho_in_in=r_in[0], nz_in=r_in[1])
    return out


def main():
    rows = []
    for G in ("CHM13", "HG002"):
        for r in (50000, 20000, 10000):
          for armset in (0, 3, 4):
            o = run(G, r, armset)
            rows.append(o)
            print(G, r, "set", armset, f"total_w {o['total_weight']:.4f} in_in {o['in_in_pct']:.3f} far_in {o['far_in_pct']:.3f} "
                  f"far_far {o['far_far_pct']:.3f} phr_in {o['phr_in_pct']:.3f} phr_phr {o['phr_phr_pct']:.3f} "
                  f"phr_far {o['phr_far_pct']:.3f} phr_side {o['phr_side_pct']:.3f} | "
                  f"pairs {o['n_pairs_finite']} phr-side {o['n_pairs_phr_side']} | "
                  f"rho all {o['rho_all']:.4f} phr-side {o['rho_phr_side']:.4f} no-phr {o['rho_no_phr_side']:.4f} "
                  f"in-in {o['rho_in_in']:.4f}", flush=True)
    hdr = list(rows[0].keys())
    with open(f"{OUTDIR}/side_shares_check.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in hdr) + "\n")


if __name__ == "__main__":
    main()
