#!/usr/bin/env python3
"""Lane B common library: load the flank-bridge Hi-C contact universe for one genome/resolution,
reconstruct the exact published-bin and exact-100kb-window universes with the same weights and
normalisation as fb_series.py (flank_bridge, 2026-12-29), and expose per-contact features and masks.

All definitions follow /moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/flank_bridge/scripts/fb_series.py
and contact_copies.py (md5 recorded in reconciliation/lanes/B/commands.log and report.md).
"""
import collections, csv, gzip, importlib.util, itertools, os
import numpy as np
from scipy.stats import spearmanr, rankdata

MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
FB = f"{MOOSE}/flank_bridge"
REPO = "/home/erikg/phrs"
DIST_TSV = f"{FB}/repo_data/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
COMM_TSV = f"{FB}/repo_data/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"
JACCARD_TSV = f"{FB}/scripts/arm_pair_jaccard.tsv"
ARMSETS_TSV = f"{FB}/data_fb/armsets_phrflank.tsv"
COPIES_PY = f"{FB}/scripts/contact_copies.py"

_spec = importlib.util.spec_from_file_location("contact_copies", COPIES_PY)
_copies_mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_copies_mod)
copies = _copies_mod.copies

DIST_ACRO = {"chr13_p", "chr14_p", "chr15_p", "chr21_p", "chr22_p"}
arm = lambda a: a.replace("_MATERNAL", "").replace("_PATERNAL", "")
chrom = lambda a: a.rsplit("_", 1)[0]
base_chr = lambda c: c
STRIP = ("_MATERNAL", "_PATERNAL", "_HAP1", "_HAP2")


def read_dist(path=DIST_TSV):
    rows = [r for r in csv.reader(open(path), delimiter="\t")]
    cols = [c for c in rows[0] if c]
    D = {(r[0], c): float(v) for r in rows[1:] for c, v in zip(cols, r[1:])}
    order = [r[0] for r in rows[1:]]
    return D, order


def read_jaccard(path=JACCARD_TSV):
    J = {}
    for x in csv.DictReader(open(path), delimiter="\t"):
        a, b = x["arm_a"], x["arm_b"]
        J[(a, b)] = float(x["mean_jaccard"])
        J[(b, a)] = float(x["mean_jaccard"])
    return J


class GenomeData:
    """One genome, one resolution. All pair arrays are over P: pairs whose two 50 kb bins are
    flank bins, i.e. the published-bin union; exact-window pairs are the subset m_in."""

    def __init__(self, G, res=50000):
        self.G = G
        self.r = int(res)
        self.reads_f = f"{MOOSE}/realdist/neighbours/{G}.reads.tsv.gz"
        self.places_f = f"{FB}/data_fb/{G}.places.tsv.gz"
        self.bins_f = f"{FB}/data_fb/{G}_50000_bins.tsv.gz"
        self.win_f = f"{FB}/data_fb/{G}.windows.tsv"
        self.pairs_f = f"{FB}/step3/pairs_flank_{G}.v3.tsv.gz"
        self._load()
        self._masks()
        self._prep_arms()

    def _load(self):
        G, r = self.G, self.r
        Wt = {}
        self.size = collections.Counter()
        for l in gzip.open(self.bins_f, "rt"):
            f = l.rstrip("\n").split("\t")
            if f[0] == "chrom":
                continue
            Wt[(f[0], int(f[1]))] = float(f[3]) if f[3] not in ("", "nan", "NaN") else np.nan
            self.size[f[0]] = max(self.size[f[0]], int(f[1]) + 50000)
        self.Wt = Wt
        W = list(csv.DictReader(open(self.win_f), delimiter="\t"))
        self.W = W
        self.labels = [w["end"] for w in W]
        self.ix = {a: i for i, a in enumerate(self.labels)}
        self.flank = {}
        for w in W:
            e = int(w["edge"])
            c = w["chrom"]
            q = w["arm"] == "q"
            lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, self.size[c]))
            bs = {(c, s) for s in range((lo // r) * r, ((hi - 1) // r + 1) * r, r) if (c, s) in Wt}
            self.flank[w["end"]] = (c, lo, hi, bs, e, q)
        self.sz = {e: self.flank[e][2] - self.flank[e][1] for e in self.labels}

        # reads table: own edits per end
        RE = collections.defaultdict(dict)
        self.reads_region = {}
        for x in csv.DictReader(gzip.open(self.reads_f, "rt"), delimiter="\t"):
            RE[x["read"]][x["end"]] = int(x["edits"])
            self.reads_region[x["read"]] = x["region"]
        self.RE = RE
        # places table: other_a/other_b + re-aligned mapq/distance
        PL = {x["read"]: x for x in csv.DictReader(gzip.open(self.places_f, "rt"), delimiter="\t")}
        self.PL = PL

        P = []
        for l in gzip.open(self.pairs_f, "rt"):
            f = l.rstrip("\n").split("\t")
            rd_, e1, c1, p1, e2, c2, p2, mq1, mq2 = f
            p1, p2 = int(p1), int(p2)
            b1 = (c1, ((p1 - 1) // r) * r)
            b2 = (c2, ((p2 - 1) // r) * r)
            if b1 not in self.flank[e1][3] or b2 not in self.flank[e2][3]:
                continue
            inside = (self.flank[e1][1] <= p1 < self.flank[e1][2] and
                      self.flank[e2][1] <= p2 < self.flank[e2][2])
            P.append((rd_, e1, e2, b1, b2, min(int(mq1), int(mq2)), inside, p1, p2, c1, c2))
        self.P = P
        self.nP = len(P)

        # per-pair read-level features (exactly fb_series definitions)
        n = len(P)
        rd_arr = [p[0] for p in P]
        e1_arr = [p[1] for p in P]
        e2_arr = [p[2] for p in P]
        self.rd = rd_arr
        self.e1 = e1_arr
        self.e2 = e2_arr
        self.m_ed = np.array([max(RE[p_[0]][p_[1]], RE[p_[0]][p_[2]])
                              if p_[0] in RE and len(RE[p_[0]]) == 2 else -1 for p_ in P])
        self.m_mg = np.array([min(int(PL[p_[0]]["other_a"]), int(PL[p_[0]]["other_b"]))
                              if p_[0] in PL else -1 for p_ in P])
        self.m_mq = np.array([p_[5] for p_ in P])
        self.m_in = np.array([p_[6] for p_ in P])
        # re-aligned places features (for mappability / distance comparisons)
        self.pl_mq = np.array([int(PL[p_[0]]["mapq"]) if p_[0] in PL else -1 for p_ in P])
        self.pl_dist = np.array([[int(PL[p_[0]]["distance_a"]), int(PL[p_[0]]["distance_b"])]
                                 if p_[0] in PL else [-1, -1] for p_ in P], int)
        # positions and side classification relative to the PHR edge
        # side code per mate: 0 flank (inside exact 0-100 kb window), 1 PHR-side, 2 far overhang (beyond 100 kb inward)
        side1 = np.empty(n, int)
        side2 = np.empty(n, int)
        for k, p in enumerate(P):
            for arr, e, pos in ((side1, p[1], p[7]), (side2, p[2], p[8])):
                c, lo, hi, bs, edge, q = self.flank[e]
                if lo <= pos < hi:
                    arr[k] = 0
                elif (q and pos >= edge) or ((not q) and pos < edge):
                    arr[k] = 1
                else:
                    arr[k] = 2
        self.side1 = side1
        self.side2 = side2

        # copies / overlap, same as fb_series
        _, piece = copies([self.reads_f], {})
        use = {}
        for rd_, e1, e2, b1, b2, mq, ins, p1, p2, c1, c2 in P:
            re_ = RE.get(rd_)
            pl = PL.get(rd_)
            if re_ is not None and pl is not None and max(re_[e1], re_[e2]) <= 10 and \
               min(int(pl["other_a"]), int(pl["other_b"])) >= 3:
                use[(0, rd_)] = [(0, 1)]
        copy, _ = copies([self.reads_f], use)
        self.m_ov = np.array([(0, p_[0]) in piece for p_ in P])
        self.m_cp = np.array([p_[0] in copy for p_ in P])
        self.RD = self.m_ed >= 0

        # bin weights, arms membership and per-pair matrix values are filled in _prep_arms
        self.B1 = np.array([Wt[p[3]] for p in P], float)
        self.B2 = np.array([Wt[p[4]] for p in P], float)
        self.wfin = ~(np.isnan(self.B1) | np.isnan(self.B2))
        # contact weight before normalisation: B1*B2; plus distance to PHR edge for each mate
        self.mate_weights = np.c_[self.B1, self.B2]

    def _masks(self):
        m = self
        E = m.m_in
        m.steps_cum = [
            ("ex_all", E),
            ("ex_readable", E & m.RD),
            ("ex_mapq2", E & (m.m_mq >= 2)),
            ("ex_edits10", E & m.RD & (m.m_ed <= 10)),
            ("ex_nooverlap", E & m.RD & (m.m_ed <= 10) & ~m.m_ov),
            ("ex_nocopies", E & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp),
            ("ex_margin0", E & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp & (m.m_mg >= 0)),
            ("ex_margin1", E & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp & (m.m_mg >= 1)),
            ("ex_margin2", E & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp & (m.m_mg >= 2)),
            ("ex_margin3", E & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp & (m.m_mg >= 3)),
            ("ex_margin9", E & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp & (m.m_mg >= 9)),
            ("ex_mapq2_edits10", E & (m.m_mq >= 2) & m.RD & (m.m_ed <= 10)),
            ("ex_mapq2_nooverlap", E & (m.m_mq >= 2) & m.RD & (m.m_ed <= 10) & ~m.m_ov),
            ("ex_mapq2_margin0", E & (m.m_mq >= 2) & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp & (m.m_mg >= 0)),
            ("ex_mapq2_margin1", E & (m.m_mq >= 2) & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp & (m.m_mg >= 1)),
            ("ex_mapq2_margin2", E & (m.m_mq >= 2) & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp & (m.m_mg >= 2)),
            ("ex_mapq2_margin3", E & (m.m_mq >= 2) & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp & (m.m_mg >= 3)),
            ("ex_mapq2_margin9", E & (m.m_mq >= 2) & m.RD & (m.m_ed <= 10) & ~m.m_ov & ~m.m_cp & (m.m_mg >= 9)),
        ]
        m.steps_single = [
            ("ex_f_mapq2_alone", E & (m.m_mq >= 2)),
            ("ex_f_edits10_alone", E & m.RD & (m.m_ed <= 10)),
            ("ex_f_nooverlap_alone", E & m.RD & ~m.m_ov),
            ("ex_f_nocopies_alone", E & m.RD & ~m.m_cp),
            ("ex_f_margin0_alone", E & m.RD & (m.m_mg >= 0)),
            ("ex_f_margin1_alone", E & m.RD & (m.m_mg >= 1)),
            ("ex_f_margin2_alone", E & m.RD & (m.m_mg >= 2)),
            ("ex_f_margin3_alone", E & m.RD & (m.m_mg >= 3)),
            ("ex_f_margin9_alone", E & m.RD & (m.m_mg >= 9)),
        ]
        m.steps_all = [("pub_bins_all", np.ones(m.nP, bool))] + m.steps_cum + m.steps_single

    def _prep_arms(self):
        self.D, self.Dorder = read_dist()
        self.J = read_jaccard()
        self.COM = {}
        for x in csv.DictReader(open(COMM_TSV), delimiter="\t"):
            self.COM[arm(x.get("arm") or x["ChromArm"])] = x.get("community") or x["Community"]
        self.EXM_all = set()
        self.EXM_g = set()
        for x in csv.DictReader(open(ARMSETS_TSV), delimiter="\t"):
            if x["excluded_100pct"] == "1":
                self.EXM_all.add(x["arm"])
                if x["genome"] == self.G:
                    self.EXM_g.add(x["arm"])
        self.Aall = sorted({arm(a) for a in self.labels})

    def arm_setup(self, armset=0):
        """Return ArmSet object with arms, pair universe, combos, similarity classes and per-pair val."""
        G = self.G
        if armset == 3:
            A = [a for a in self.Aall if a in self.Dorder and a not in self.EXM_g]
        elif armset == 4:
            A = [a for a in self.Aall if a in self.Dorder and a not in self.EXM_g and a not in ("chrX_q", "chrY_q")]
        else:
            A = [a for a in self.Aall if a in self.Dorder
                 and not (armset >= 1 and a in DIST_ACRO)
                 and not (armset >= 2 and chrom(a) in ("chrX", "chrY"))]
        ai = {a: i for i, a in enumerate(A)}
        nA = len(A)
        labels = self.labels
        combos = np.zeros((nA, nA), int)
        for i, a in enumerate(labels):
            for j, b in enumerate(labels):
                if i != j and arm(a) in ai and arm(b) in ai:
                    combos[ai[arm(a)], ai[arm(b)]] += 1
        # per-pair arm indices and weights
        n = self.nP
        a1 = np.full(n, -1, int)
        a2 = np.full(n, -1, int)
        for k in range(n):
            a, b = ai.get(arm(self.e1[k])), ai.get(arm(self.e2[k]))
            if a is not None and b is not None:
                a1[k], a2[k] = a, b
        karm = (a1 >= 0) & (a2 >= 0) & (a1 != a2) & \
               np.array([chrom(A[x]) != chrom(A[y]) if x >= 0 and y >= 0 else False
                         for x, y in zip(a1, a2)])
        # per-pair value exactly as in fb_series: B1*B2 / (sz_e1+sz_e2) / combos[a1,a2]
        sz1 = np.array([self.sz[e] for e in self.e1], float)
        sz2 = np.array([self.sz[e] for e in self.e2], float)
        val = self.B1 * self.B2 / (sz1 + sz2) / np.maximum(combos[a1.clip(0), a2.clip(0)], 1)
        val[~karm | ~self.wfin] = np.nan
        pairs = [(i, j) for i, j in itertools.combinations(range(nA), 2)
                 if chrom(A[i]) != chrom(A[j]) and (A[i], A[j]) in self.D]
        II = np.array([i for i, j in pairs], int)
        JJ = np.array([j for i, j in pairs], int)
        S = np.array([[1.0 - self.D[(A[i], A[j])] if (A[i], A[j]) in self.D else np.nan
                       for j in range(nA)] for i in range(nA)])
        sim_pairs = S[II, JJ]
        pos = sim_pairs[sim_pairs > 0]
        q2, q3 = np.quantile(pos, [.5, .75])
        cls_pair = np.where(sim_pairs > q3, 2, np.where(sim_pairs > q2, 1, 0))
        cls_map = {}
        for t, (i, j) in enumerate(pairs):
            cls_map[frozenset((i, j))] = int(cls_pair[t])
        J_pairs = np.array([self.J.get((A[i], A[j]), np.nan) for i, j in pairs])
        return dict(arms=A, ai=ai, nA=nA, combos=combos, a1=a1, a2=a2, karm=karm, val=val,
                    pairs=pairs, II=II, JJ=JJ, S=S, sim_pairs=sim_pairs, q2=q2, q3=q3,
                    cls_pair=cls_pair, cls_map=cls_map, J_pairs=J_pairs)

    def make_matrix(self, A_, mask):
        """Aggregate masked pairs to the arm-level matrix (same normalisation as fb_series)."""
        M = np.zeros((A_["nA"], A_["nA"]), float)
        use = mask & A_["karm"] & self.wfin
        idx = np.nonzero(use)[0]
        if len(idx):
            np.add.at(M, (A_["a1"][idx], A_["a2"][idx]), A_["val"][idx])
            np.add.at(M, (A_["a2"][idx], A_["a1"][idx]), A_["val"][idx])
        return M

    def rho_matrix(self, A_, M, nonzero_only=False):
        c = M[A_["II"], A_["JJ"]]
        s = A_["sim_pairs"]
        if nonzero_only:
            m = c > 0
            if m.sum() < 3:
                return np.nan
            s, c = s[m], c[m]
        if np.std(s) == 0 or np.std(c) == 0:
            return np.nan
        return float(spearmanr(s, c)[0])


def matrix_from_indices(A_, idx, vals=None):
    """Build arm-level matrix from selected pair indices (uses A_['val'] unless vals supplied)."""
    M = np.zeros((A_["nA"], A_["nA"]), float)
    v = A_["val"][idx] if vals is None else vals
    np.add.at(M, (A_["a1"][idx], A_["a2"][idx]), v)
    np.add.at(M, (A_["a2"][idx], A_["a1"][idx]), v)
    return M


def rho_from_selected(A_, idx, vals=None):
    M = matrix_from_indices(A_, idx, vals)
    return spearmanr(A_["sim_pairs"], M[A_["II"], A_["JJ"]])[0]


def rank_z(x):
    x = np.asarray(x, float)
    sd = x.std(ddof=1)
    return (x.mean(), sd)
