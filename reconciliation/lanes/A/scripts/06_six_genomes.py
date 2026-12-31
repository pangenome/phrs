#!/usr/bin/env python3
"""Lane A step 5: extend the exact-window flank bridge to the six Hi-C genomes.

Uses the read-level places tables (re-aligned distances from the PHR edge, own edits <= 10,
non-overlapping mates, copies removed as in neighbour_contacts.py), the fixed 50 kb balance
weights of each real map and the flank window normalisation of fb_m6b.py.  Computes the
inter-chromosomal Mantel rho per genome, the mean over six and the rho of the summed
contact matrices for both mate-distance windows (0-100 kb, 100-600 kb), margins 0,1,2,3,9
and arm sets all / main (clean) / noXY.  Compares against tables/m6b.tsv and
item3_combined.tsv of the flank bridge.
"""
import collections, csv, gzip, itertools, os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUTDIR = os.path.join(LANE, "tables")
MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
REPO = "/home/erikg/phrs"
GEN = ("CHM13", "HG002", "HG00658", "NA19036", "HG02148", "HG02559")
BN = lambda c: (re.match(r"chr[0-9XYM]+", c) or [c])[0]
CH = lambda a: a.rsplit("_", 1)[0]
WIN = {"0-100kb": (0, 100000), "100-600kb": (100000, 600000)}


def spear(x, y):
    from scipy.stats import rankdata
    rx = rankdata(x); ry = rankdata(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    d = np.sqrt((rx * rx).sum() * (ry * ry).sum())
    return float((rx * ry).sum() / d) if d > 0 else np.nan


def load_dist():
    rows = list(csv.reader(open(f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"), delimiter="\t"))
    cols = [c for c in rows[0] if c]
    D = {(r[0], c): float(v) for r in rows[1:] for c, v in zip(cols, r[1:])}
    return D, {r[0] for r in rows[1:]}


D, KNOWN = load_dist()
EX = collections.defaultdict(set)
for x in csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1":
        EX[x["genome"]].add(x["arm"])
_CACHE = {}


_PLACES = {}


def load_places(g):
    if g not in _PLACES:
        rows = []
        with gzip.open(f"{MOOSE}/simhic_final33/realdist/neighbours/{g}.places.tsv.gz", "rt") as f:
            for x in csv.DictReader(f, delimiter="\t"):
                rows.append((x["end_a"], x["end_b"], int(x["distance_a"]), int(x["distance_b"]),
                             int(x["other_a"]), int(x["other_b"])))
        _PLACES[g] = rows
    return _PLACES[g]


def matrices(g, win, margin, armset):
    key = (g, armset)
    if key not in _CACHE:
        Wt = {}; size = collections.Counter()
        with gzip.open(f"{MOOSE}/simhic_final33/flank_bridge/data_fb/{g}_50000_bins.tsv.gz", "rt") as f:
            for l in f:
                fld = l.rstrip("\n").split("\t")
                if fld[0] == "chrom":
                    continue
                Wt[(fld[0], int(fld[1]))] = float(fld[3]) if fld[3] not in ("", "nan", "NaN") else np.nan
                size[fld[0]] = max(size[fld[0]], int(fld[1]) + 50000)
        W = list(csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/data_fb/{g}.windows.tsv"), delimiter="\t"))
        flank = {}
        for w in W:
            e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
            lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, size[c]))
            flank[w["end"]] = (c, e, q, lo, hi)
        ends = [w["end"] for w in W]
        arm_of = {e: BN(e) + e[-2:] for e in ends}
        arms = sorted({arm_of[e] for e in ends if arm_of[e] in KNOWN})
        if armset in ("main", "noXY"):
            arms = [a for a in arms if a not in EX[g]]
        if armset == "noXY":
            arms = [a for a in arms if a not in ("chrX_q", "chrY_q")]
        ai = {a: i for i, a in enumerate(arms)}
        n = len(arms)
        combos = np.zeros((n, n), int)
        for i, e1 in enumerate(ends):
            for j, e2 in enumerate(ends):
                a, b = arm_of[e1], arm_of[e2]
                if i != j and a in ai and b in ai:
                    combos[ai[a], ai[b]] += 1
        sz = {e: flank[e][4] - flank[e][3] for e in ends}
        _CACHE[key] = dict(Wt=Wt, flank=flank, ends=ends, arm_of=arm_of, arms=arms, ai=ai, combos=combos, sz=sz)
    st = _CACHE[key]
    ai = st["ai"]; n = len(st["arms"]); combos = st["combos"]; flank = st["flank"]; Wt = st["Wt"]
    sz = st["sz"]; arm_of = st["arm_of"]
    lo_w, hi_w = WIN[win]
    M = np.zeros((n, n))
    n_pass = 0; n_weight = 0
    for ea, eb, da, db, oa, ob in load_places(g):
        if not (lo_w <= da < hi_w and lo_w <= db < hi_w):
            continue
        if min(oa, ob) < margin:
            continue
        if ea not in flank or eb not in flank:
            continue
        a, b = arm_of[ea], arm_of[eb]
        if a not in ai or b not in ai or a == b or CH(a) == CH(b):
            continue
        n_pass += 1
        w = []
        for e, d in ((ea, da), (eb, db)):
            c, edge, q, lo, hi = flank[e]
            pos = edge - d if q else edge + d
            w.append(Wt.get((c, ((pos - 1) // 50000) * 50000), np.nan))
        if np.isnan(w[0]) or np.isnan(w[1]):
            continue
        n_weight += 1
        v = w[0] * w[1] / (sz[ea] + sz[eb])
        M[ai[a], ai[b]] += v; M[ai[b], ai[a]] += v
    for i in range(n):
        for j in range(n):
            if i != j:
                M[i, j] /= max(combos[i, j], 1)
    arms = st["arms"]
    pairs = [(i, j) for i, j in itertools.combinations(range(n), 2)
             if CH(arms[i]) != CH(arms[j]) and (arms[i], arms[j]) in D]
    return arms, pairs, M, n_pass, n_weight


def run(win, armset, margin):
    ARMS = {}; PAIRS = {}; MM = {}; NP = {}; NW = {}
    for g in GEN:
        ARMS[g], PAIRS[g], MM[g], NP[g], NW[g] = matrices(g, win, margin, armset)
    U = sorted(set().union(*[set(ARMS[g]) for g in GEN]))
    ui = {a: i for i, a in enumerate(U)}; nU = len(U)
    Sfull = np.array([[1.0 - D[(U[i], U[j])] if (U[i], U[j]) in D else np.nan for j in range(nU)] for i in range(nU)])
    UP = [(i, j) for i, j in itertools.combinations(range(nU), 2) if CH(U[i]) != CH(U[j]) and (U[i], U[j]) in D]
    UII = np.array([i for i, j in UP]); UJJ = np.array([j for i, j in UP])
    Ssum = np.zeros((nU, nU))
    rho_g = {}; rho_g_pairs = {}
    for g in GEN:
        for (i, j) in PAIRS[g]:
            a, b = ui[ARMS[g][i]], ui[ARMS[g][j]]
            Ssum[a, b] += MM[g][i, j]; Ssum[b, a] += MM[g][i, j]
        if PAIRS[g]:
            ii = np.array([i for i, j in PAIRS[g]]); jj = np.array([j for i, j in PAIRS[g]])
            simg = Sfull[np.ix_([ui[a] for a in ARMS[g]], [ui[a] for a in ARMS[g]])][ii, jj]
            cg = np.array([MM[g][i, j] for i, j in PAIRS[g]])
            rho_g[g] = spear(simg, cg); rho_g_pairs[g] = len(PAIRS[g])
        else:
            rho_g[g] = np.nan; rho_g_pairs[g] = 0
    rho_sum = spear(Sfull[UII, UJJ], Ssum[UII, UJJ]) if len(UP) else np.nan
    return dict(rho_g=rho_g, mean=float(np.nanmean(list(rho_g.values()))), summed=rho_sum,
                pairs_g=rho_g_pairs, n_pass=NP, n_weight=NW)


def main():
    rows = []
    for win in ("0-100kb", "100-600kb"):
        for armset in ("all", "main", "noXY"):
            for margin in (0, 1, 2, 3, 9):
                r = run(win, armset, margin)
                for g in GEN:
                    rows.append(dict(window=win, armset=armset, margin=margin, stat=g,
                                     rho=r["rho_g"][g], n_pairs=r["pairs_g"][g],
                                     n_contacts_pass=r["n_pass"][g], n_contacts_weight=r["n_weight"][g]))
                rows.append(dict(window=win, armset=armset, margin=margin, stat="mean_of_six",
                                 rho=r["mean"], n_pairs=sum(r["pairs_g"].values()),
                                 n_contacts_pass=sum(r["n_pass"].values()),
                                 n_contacts_weight=sum(r["n_weight"].values())))
                rows.append(dict(window=win, armset=armset, margin=margin, stat="summed_contacts",
                                 rho=r["summed"], n_pairs=np.nan,
                                 n_contacts_pass=sum(r["n_pass"].values()),
                                 n_contacts_weight=sum(r["n_weight"].values())))
                print(win, armset, margin, "mean", round(r["mean"], 4), "sum", round(r["summed"], 4),
                      "counts", {g: r["n_pass"][g] for g in GEN}, flush=True)
    hdr = ["window", "armset", "margin", "stat", "rho", "n_pairs", "n_contacts_pass", "n_contacts_weight"]
    with open(f"{OUTDIR}/six_genomes_check.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in hdr) + "\n")

    # compare against m6b.tsv
    m6 = {(x["window"], x["armset"], int(x["margin"]), x["statistic"]): float(x["rho"]) for x in
          csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/tables/m6b.tsv"), delimiter="\t")}
    mine = {(r["window"], r["armset"], r["margin"], r["stat"]): r["rho"] for r in rows}
    diffs = []
    for k, v in m6.items():
        if k in mine:
            if not np.isclose(v, mine[k], atol=5e-5):
                diffs.append((k, v, mine[k], abs(v - mine[k])))
        else:
            diffs.append((k, v, "missing", None))
    print("m6b rows:", len(m6), "compared; differences >5e-5:", len(diffs))
    for d in diffs[:30]:
        print("DIFF", d)
    # item3 contact counts, main margin 1/2/3/9
    it = {(x["genome"], x["armset"], int(x["margin"])): x for x in
          csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/tables/item3_combined.tsv"), delimiter="\t")}
    bad = []
    for r in rows:
        if r["window"] == "0-100kb" and r["armset"] in ("main", "noXY") and r["stat"] in GEN and r["margin"] >= 1:
            k = (r["stat"], r["armset"], r["margin"])
            if k in it:
                want = int(it[k]["n_contacts"])
                if want != r["n_contacts_pass"]:
                    bad.append((k, want, r["n_contacts_pass"], r["n_contacts_weight"]))
    print("item3 contact-count mismatches (n_pass):", len(bad))
    for b in bad[:30]:
        print("COUNTDIFF", b)


if __name__ == "__main__":
    main()
