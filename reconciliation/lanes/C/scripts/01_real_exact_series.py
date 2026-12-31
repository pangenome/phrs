#!/usr/bin/env python3
"""Independent recomputation of the real exact-100kb-window flank Mantel series (50 kb) for HG002 and CHM13,
clean arms (armset 3) and all arms (armset 0), from the primary pairs/reads/places tables.
Mirrors the definitions in flank_bridge/scripts/fb_series.py but is self-contained.
Outputs:
  tables/real_exact_series_50k.tsv
  tables/real_exact_pairs_armpair.tsv
"""
import collections, csv, gzip, itertools, os, sys
import numpy as np
from scipy.stats import spearmanr

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
FB = f"{SIM}/flank_bridge"
OUT = f"{REPO}/reconciliation/lanes/C/tables"
sys.path.insert(0, f"{REPO}/scripts/hic")
from contact_copies import copies

RES = 50000
DIST = f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
rowsd = list(csv.reader(open(DIST), delimiter="\t"))
cols = [c for c in rowsd[0] if c]
D = {(x[0], c): float(v) for x in rowsd[1:] for c, v in zip(cols, x[1:])}
KNOWN = {x[0] for x in rowsd[1:]}
arm = lambda a: a.replace("_MATERNAL", "").replace("_PATERNAL", "")
chrom = lambda a: a.rsplit("_", 1)[0]
DIST_ACRO = {"chr13_p", "chr14_p", "chr15_p", "chr21_p", "chr22_p"}

# arm sets: 0 all arms; 3 clean arms (excluded_100pct == 1 per genome)
EXM = collections.defaultdict(set)
for x in csv.DictReader(open(f"{FB}/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1": EXM[x["genome"]].add(x["arm"])

series_rows = []
armpair_out = []

for G in ("CHM13", "HG002"):
    print("genome", G, flush=True)
    Wt = {}; size = collections.Counter()
    binsf = f"{FB}/data_fb/{G}_50000_bins.tsv.gz"
    for l in gzip.open(binsf, "rt"):
        f = l.rstrip("\n").split("\t")
        if f[0] == "chrom": continue
        Wt[(f[0], int(f[1]))] = float(f[3]) if f[3] not in ("", "nan", "NaN") else np.nan
        size[f[0]] = max(size[f[0]], int(f[1]) + RES)
    W = list(csv.DictReader(open(f"{FB}/data_fb/{G}.windows.tsv"), delimiter="\t"))
    labels = [w["end"] for w in W]; ix = {a: i for i, a in enumerate(labels)}
    flank = {}
    for w in W:
        e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
        lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, size[c]))
        bs = {(c, s) for s in range((lo // RES) * RES, ((hi - 1) // RES + 1) * RES, RES) if (c, s) in Wt}
        flank[w["end"]] = (c, lo, hi, bs)
    sz = {e: flank[e][2] - flank[e][1] for e in flank}

    # real pairs in the bins covering the 100 kb flank of two different-chromosome ends
    P = []
    pairsf = f"{FB}/step3/pairs_flank_{G}.v3.tsv.gz"
    for l in gzip.open(pairsf, "rt"):
        f = l.rstrip("\n").split("\t")
        rd_, e1, c1, p1, e2, c2, p2, mq1, mq2 = f
        b1 = (c1, ((int(p1) - 1) // RES) * RES); b2 = (c2, ((int(p2) - 1) // RES) * RES)
        if e1 not in flank or e2 not in flank: continue
        if b1 not in flank[e1][3] or b2 not in flank[e2][3]: continue
        inside = flank[e1][1] <= int(p1) < flank[e1][2] and flank[e2][1] <= int(p2) < flank[e2][2]
        P.append((rd_, e1, e2, b1, b2, min(int(mq1), int(mq2)), inside))
    print(G, "pairs in window bins", len(P), "inside", sum(x[6] for x in P), flush=True)

    readsf = f"{SIM}/realdist/neighbours/{G}.reads.tsv.gz"
    RE = collections.defaultdict(dict)
    for x in csv.DictReader(gzip.open(readsf, "rt"), delimiter="\t"):
        RE[x["read"]][x["end"]] = int(x["edits"])
    PL = {x["read"]: x for x in csv.DictReader(gzip.open(f"{SIM}/realdist/neighbours/{G}.places.tsv.gz", "rt"), delimiter="\t")}
    print(G, "reads", len(RE), "places", len(PL), flush=True)

    m_ed = np.array([max(RE[p_[0]][p_[1]], RE[p_[0]][p_[2]]) if p_[0] in RE and len(RE[p_[0]]) == 2 and p_[1] in RE[p_[0]] and p_[2] in RE[p_[0]] else -1 for p_ in P])
    m_mg = np.array([min(int(PL[p_[0]]["other_a"]), int(PL[p_[0]]["other_b"])) if p_[0] in PL else -1 for p_ in P])
    m_mq = np.array([p_[5] for p_ in P])
    m_in = np.array([p_[6] for p_ in P])
    RD = m_ed >= 0
    # copies and overlapping mates
    _, piece = copies([readsf], {})
    use = {}
    for rd_, e1, e2, b1, b2, mq, ins in P:
        re_ = RE.get(rd_); pl = PL.get(rd_)
        if re_ is not None and pl is not None and len(re_) == 2 and max(re_[e1], re_[e2]) <= 10 and min(int(pl["other_a"]), int(pl["other_b"])) >= 3:
            use[(0, rd_)] = [(0, 1)]
    copy, _ = copies([readsf], use)
    print(G, "overlap mates", sum(1 for x in P if (0, x[0]) in piece), "copies", len(copy), flush=True)
    m_ov = np.array([(0, p_[0]) in piece for p_ in P])
    m_cp = np.array([p_[0] in copy for p_ in P])

    L1 = np.array([ix[p_[1]] for p_ in P]); L2 = np.array([ix[p_[2]] for p_ in P])
    B1 = np.array([Wt[p_[3]] for p_ in P], float); B2 = np.array([Wt[p_[4]] for p_ in P], float)
    wfin = ~(np.isnan(B1) | np.isnan(B2))

    def run_armset(armset):
        if armset == 3:
            A = [a for a in sorted({arm(a) for a in labels}) if a in KNOWN and a not in EXM[G]]
        else:
            A = [a for a in sorted({arm(a) for a in labels}) if a in KNOWN]
        ai = {a: i for i, a in enumerate(A)}; nc = len(A)
        combos = np.zeros((nc, nc), int)
        for i, a in enumerate(labels):
            for j, b in enumerate(labels):
                if i != j and arm(a) in ai and arm(b) in ai: combos[ai[arm(a)], ai[arm(b)]] += 1
        pairs = [(i, j) for i, j in itertools.combinations(range(nc), 2)
                 if chrom(A[i]) != chrom(A[j]) and (A[i], A[j]) in D]
        II = np.array([i for i, j in pairs]); JJ = np.array([j for i, j in pairs])
        sim = np.array([1.0 - D[(A[i], A[j])] for i, j in pairs])
        karm = np.array([arm(p_[1]) in ai and arm(p_[2]) in ai and arm(p_[1]) != arm(p_[2]) and chrom(arm(p_[1])) != chrom(arm(p_[2])) for p_ in P])

        def matrix(mask):
            M = np.zeros((len(labels), len(labels)))
            for k in np.nonzero(mask & wfin & karm)[0]:
                v = B1[k] * B2[k]; i, j = L1[k], L2[k]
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

        global_C = {}
        def stats(mask):
            C = matrix(mask); global_C["C"] = C
            c = C[II, JJ]
            rho = spearmanr(sim, c)[0] if np.std(c) > 0 else np.nan
            return rho, int((c == 0).sum()), int(sum(1 for i in range(nc) if C[i].sum() == 0))

        E = m_in
        steps = [
            ("pub_bins_all", np.ones(len(P), bool)),
            ("ex_all", E),
            ("ex_readable", E & RD),
            ("ex_mapq2", E & (m_mq >= 2)),
            ("ex_edits10", E & RD & (m_ed <= 10)),
            ("ex_nooverlap", E & RD & (m_ed <= 10) & ~m_ov),
            ("ex_nocopies", E & RD & (m_ed <= 10) & ~m_ov & ~m_cp),
            ("ex_margin0", E & RD & (m_ed <= 10) & ~m_ov & ~m_cp & (m_mg >= 0)),
            ("ex_margin1", E & RD & (m_ed <= 10) & ~m_ov & ~m_cp & (m_mg >= 1)),
            ("ex_margin2", E & RD & (m_ed <= 10) & ~m_ov & ~m_cp & (m_mg >= 2)),
            ("ex_margin3", E & RD & (m_ed <= 10) & ~m_ov & ~m_cp & (m_mg >= 3)),
            ("ex_margin9", E & RD & (m_ed <= 10) & ~m_ov & ~m_cp & (m_mg >= 9)),
            ("ex_mapq2_edits10", E & (m_mq >= 2) & RD & (m_ed <= 10)),
            ("ex_mapq2_margin3", E & (m_mq >= 2) & RD & (m_ed <= 10) & ~m_ov & ~m_cp & (m_mg >= 3)),
            ("ex_f_mapq2_alone", E & (m_mq >= 2)),
            ("ex_f_edits10_alone", E & RD & (m_ed <= 10)),
            ("ex_f_nooverlap_alone", E & RD & ~m_ov),
            ("ex_f_margin3_alone", E & RD & (m_mg >= 3)),
        ]
        out = []
        for name, mask in steps:
            rho, nemp, nno = stats(mask)
            out.append(dict(genome=G, armset=armset, step=name, pairs_universe=len(P),
                            pairs_step=int((mask & karm).sum()), pairs_weight=int((mask & karm & wfin).sum()),
                            n_arms=nc, n_pairs=len(pairs), rho=rho, n_empty_arms_pairs=nemp, n_arms_no_contact=nno))
        C_exact = matrix(E)
        return A, C_exact, pairs, out, matrix, karm, ai, combos

    A0, C0, _, out0, matrix0, karm, ai0, combos0 = run_armset(0)
    A3, C3, pairs3, out3, matrix3, _, ai3, combos3 = run_armset(3)
    for r in out0 + out3:
        series_rows.append(r)

    # arm-pair raw and weighted counts for ex_all and ex_margin3, clean arms and all arms
    for armset, A, ai, combos, C in ((0, A0, ai0, combos0, C0), (3, A3, ai3, combos3, C3)):
        # raw counts within exact window by arm pair (unweighted, all pairs in the exact window regardless of weight)
        rc_exact = collections.Counter(); rc_clean = collections.Counter()
        for k, p_ in enumerate(P):
            if not m_in[k]: continue
            a, b = arm(p_[1]), arm(p_[2])
            if a not in ai or b not in ai or a == b or chrom(a) == chrom(b): continue
            key = tuple(sorted((a, b)))
            rc_exact[key] += 1
            if m_ed[k] >= 0 and m_ed[k] <= 10 and ~m_ov[k] and ~m_cp[k] and m_mg[k] >= 3:
                rc_clean[key] += 1
        for i in range(len(A)):
            for j in range(i + 1, len(A)):
                if chrom(A[i]) == chrom(A[j]) or (A[i], A[j]) not in D: continue
                armpair_out.append(dict(genome=G, armset=armset, arm_a=A[i], arm_b=A[j],
                                         raw_exact=rc_exact.get((A[i], A[j]), 0),
                                         raw_margin3=rc_clean.get((A[i], A[j]), 0),
                                         weighted_exact=C[i, j]))

with open(f"{OUT}/real_exact_series_50k.tsv", "w") as o:
    H = ["genome", "armset", "step", "pairs_universe", "pairs_step", "pairs_weight", "n_arms", "n_pairs",
         "rho", "n_empty_arms_pairs", "n_arms_no_contact"]
    o.write("\t".join(H) + "\n")
    for r in series_rows:
        o.write("\t".join(str(round(r[h], 6)) if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")
with open(f"{OUT}/real_exact_pairs_armpair.tsv", "w") as o:
    H = ["genome", "armset", "arm_a", "arm_b", "raw_exact", "raw_margin3", "weighted_exact"]
    o.write("\t".join(H) + "\n")
    for r in armpair_out:
        o.write("\t".join(str(r[h]) if not isinstance(r[h], float) else f"{r[h]:.8g}" for h in H) + "\n")
print(open(f"{OUT}/real_exact_series_50k.tsv").read())
