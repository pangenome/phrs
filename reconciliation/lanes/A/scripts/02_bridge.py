#!/usr/bin/env python3
"""Lane A step 2: independent reconstruction of the exact-window flank contact series.

For one genome and one resolution (50, 20 or 10 kb), starting from the HiC-Pro pairs in the
flank bin sets (step3/pairs_flank_<G>.v3.tsv.gz), the read tables (edits, overlap, copies),
the places table (extra edits on the best other chromosome), and the balance weights of the
real map, build the arm-level contact matrix and the Mantel Spearman rho for:
  - the published-bin universe (bins overlapping the 100 kb window),
  - the exact 100 kb window (both mates inside),
  - each filter alone and cumulative (MAPQ>=2, own edits<=10, no overlapping mates,
    no copies of a molecule, margin 0,1,2,3,9),
for arm sets 0=all, 1=no acrocentric p, 2=no acrocentric p and no X/Y,
3=clean (drop arms whose 100 kb flank is 100% PHR in the 5 Mb call), 4=clean and no Xq/Yq.

The matrix normalisation and statistics follow the definition of the flank bridge series
(fb_series.py): fixed balance weights from the real map, sum w1*w2 per haplotype-end pair,
divided by (window length of end 1 + window length of end 2), summed over the end pairs of
an arm pair, divided by the number of ordered end pairs of that arm pair.
Independent code; the copy/overlap detector contact_copies.py is a verbatim copy of the
flank_bridge module (md5 in tables/original_md5.txt).
"""
import argparse, collections, csv, gzip, itertools, os, sys
import numpy as np
from scipy.stats import rankdata, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUTDIR = os.path.join(LANE, "tables")
sys.path.insert(0, HERE)
from contact_copies import copies

MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
REPO = "/home/erikg/phrs"
DIST_ACRO = {"chr13_p", "chr14_p", "chr15_p", "chr21_p", "chr22_p"}
STRIP = ("_MATERNAL", "_PATERNAL")


def arm(a):
    for s in STRIP:
        a = a.replace(s, "")
    return a


def chrom(a):
    return a.rsplit("_", 1)[0]


def spear(x, y):
    rx = rankdata(x); ry = rankdata(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    d = np.sqrt((rx * rx).sum() * (ry * ry).sum())
    return float((rx * ry).sum() / d) if d > 0 else np.nan


class Series:
    def __init__(self, G, r, nperm=10000, nboot=2000, seed=20261229):
        self.G, self.r = G, r
        self.nperm, self.nboot, self.seed = nperm, nboot, seed
        self.W = list(csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/data_fb/{G}.windows.tsv"), delimiter="\t"))
        self.sizes = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{MOOSE}/HiC/{G}/chrom.sizes")}
        # balance weights for the flank bins (extracted from the mcool, checked against data_fb at 50 kb)
        self.Wt = {}
        with gzip.open(f"{OUTDIR}/weights_{G}_{r}.tsv.gz", "rt") as f:
            for x in csv.DictReader(f, delimiter="\t"):
                w = x["weight"]
                self.Wt[(x["chrom"], int(x["start"]))] = float(w) if w not in ("", "nan") else np.nan
        self.flank = {}
        self.labels = []
        for w in self.W:
            e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
            lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, self.sizes[c]))
            assert lo >= int(w["phr_start"]) and hi <= int(w["phr_end"]), (w, lo, hi)
            bins = {(c, s) for s in range((lo // r) * r, ((hi - 1) // r + 1) * r, r) if (c, s) in self.Wt}
            self.flank[w["end"]] = (c, lo, hi, bins)
            self.labels.append(w["end"])
        self.ix = {a: i for i, a in enumerate(self.labels)}
        # P: HiC-Pro pairs whose two mates are in flank bin sets of two chromosome ends
        self.P = []
        with gzip.open(f"{MOOSE}/simhic_final33/flank_bridge/step3/pairs_flank_{G}.v3.tsv.gz", "rt") as f:
            for l in f:
                fld = l.rstrip("\n").split("\t")
                rd_, e1, c1, p1, e2, c2, p2, mq1, mq2 = fld
                p1 = int(p1); p2 = int(p2)
                b1 = (c1, ((p1 - 1) // r) * r); b2 = (c2, ((p2 - 1) // r) * r)
                if b1 not in self.flank[e1][3] or b2 not in self.flank[e2][3]:
                    continue
                inside = (self.flank[e1][1] <= p1 < self.flank[e1][2]
                          and self.flank[e2][1] <= p2 < self.flank[e2][2])
                self.P.append((rd_, e1, e2, b1, b2, min(int(mq1), int(mq2)), inside))
        # read tables: edits per read and end
        self.RE = collections.defaultdict(dict)
        self.readsf = f"{MOOSE}/simhic_final33/realdist/neighbours/{G}.reads.tsv.gz"
        with gzip.open(self.readsf, "rt") as f:
            for x in csv.DictReader(f, delimiter="\t"):
                self.RE[x["read"]][x["end"]] = int(x["edits"])
        self.PL = {}
        with gzip.open(f"{MOOSE}/simhic_final33/realdist/neighbours/{G}.places.tsv.gz", "rt") as f:
            for x in csv.DictReader(f, delimiter="\t"):
                self.PL[x["read"]] = x
        # overlap of the two mates (piece) and copies among the margin>=3 contacts
        _, self.piece = copies([self.readsf], {})
        self.overlap = np.array([(0, p[0]) in self.piece for p in self.P])
        self.edits = np.array([
            max(self.RE[p[0]][p[1]], self.RE[p[0]][p[2]])
            if (p[0] in self.RE and len(self.RE[p[0]]) == 2 and p[1] in self.RE[p[0]] and p[2] in self.RE[p[0]])
            else -1 for p in self.P])
        self.margin = np.array([
            min(int(self.PL[p[0]]["other_a"]), int(self.PL[p[0]]["other_b"])) if p[0] in self.PL else -1
            for p in self.P])
        use = {}
        for p, ed, mg in zip(self.P, self.edits, self.margin):
            if ed >= 0 and ed <= 10 and mg >= 3:
                use[(0, p[0])] = [(0, 1)]
        self.copy, _ = copies([self.readsf], use)
        self.iscopy = np.array([p[0] in self.copy for p in self.P])
        self.readable = self.edits >= 0
        self.mapq = np.array([p[5] for p in self.P])
        self.inside = np.array([p[6] for p in self.P])
        self.B1 = np.array([self.Wt[p[3]] for p in self.P], float)
        self.B2 = np.array([self.Wt[p[4]] for p in self.P], float)
        self.wfin = ~(np.isnan(self.B1) | np.isnan(self.B2))
        self.sz = {w["end"]: self.flank[w["end"]][2] - self.flank[w["end"]][1] for w in self.W}
        # arm sets
        rowsd = list(csv.reader(open(f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"), delimiter="\t"))
        cols = [c for c in rowsd[0] if c]
        self.D = {(r_[0], c): float(v) for r_ in rowsd[1:] for c, v in zip(cols, r_[1:])}
        self.known = {r_[0] for r_ in rowsd[1:]}
        self.Aall = sorted({arm(a) for a in self.labels})
        self.EXM = set()
        for x in csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
            if x["genome"] == G and x["excluded_100pct"] == "1":
                self.EXM.add(x["arm"])
        commf = f"{REPO}/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"
        self.COM = {r_["ChromArm"]: r_["Community"] for r_ in csv.DictReader(open(commf), delimiter="\t")}
        self.cache = {}

    def arms_for(self, armset):
        if armset == 0:
            A = [a for a in self.Aall if a in self.known]
        elif armset == 1:
            A = [a for a in self.Aall if a in self.known and a not in DIST_ACRO]
        elif armset == 2:
            A = [a for a in self.Aall if a in self.known and a not in DIST_ACRO
                 and chrom(a) not in ("chrX", "chrY")]
        elif armset == 3:
            A = [a for a in self.Aall if a in self.known and a not in self.EXM]
        elif armset == 4:
            A = [a for a in self.Aall if a in self.known and a not in self.EXM
                 and a not in ("chrX_q", "chrY_q")]
        else:
            raise ValueError(armset)
        return A

    def prep(self, armset):
        if armset in self.cache:
            return self.cache[armset]
        A = self.arms_for(armset)
        ai = {a: i for i, a in enumerate(A)}
        nc = len(A)
        combos = np.zeros((nc, nc), int)
        for i, a in enumerate(self.labels):
            for j, b in enumerate(self.labels):
                if i != j and arm(a) in ai and arm(b) in ai:
                    combos[ai[arm(a)], ai[arm(b)]] += 1
        L1 = np.array([self.ix[p[1]] for p in self.P])
        L2 = np.array([self.ix[p[2]] for p in self.P])
        karm = np.array([arm(p[1]) in ai and arm(p[2]) in ai and arm(p[1]) != arm(p[2])
                         and chrom(arm(p[1])) != chrom(arm(p[2])) for p in self.P])
        pairs = [(i, j) for i, j in itertools.combinations(range(nc), 2)
                 if chrom(A[i]) != chrom(A[j]) and (A[i], A[j]) in self.D]
        II = np.array([i for i, j in pairs]); JJ = np.array([j for i, j in pairs])
        S = np.array([[1.0 - self.D[(A[i], A[j])] for j in range(nc)] for i in range(nc)])
        sim_pairs = S[II, JJ]
        pos = sim_pairs[sim_pairs > 0]
        q2, q3 = np.quantile(pos, [.5, .75])
        cls_pair = np.where(sim_pairs > q3, 2, np.where(sim_pairs > q2, 1, 0))
        cls_of = {(i, j): cls_pair[t] for t, (i, j) in enumerate(pairs)}
        pair_cls = -np.ones(len(self.P), int)
        for k, p in enumerate(self.P):
            a, b = ai.get(arm(p[1])), ai.get(arm(p[2]))
            if a is not None and b is not None:
                i, j = (a, b) if a < b else (b, a)
                if (i, j) in cls_of:
                    pair_cls[k] = cls_of[(i, j)]
        rng = np.random.default_rng(self.seed)
        perms = [rng.permutation(nc) for _ in range(self.nperm)]
        # precompute standardized ranked similarity for each perm, on the same pairs
        RPERM = np.empty((self.nperm, len(pairs)), float)
        for t, q in enumerate(perms):
            x = S[np.ix_(q, q)][II, JJ]
            rx = rankdata(x); rx = rx - rx.mean()
            RPERM[t] = rx / np.sqrt((rx * rx).sum())
        cw = np.array([self.COM.get(a) for a in A], dtype=object)
        chroms = np.array([chrom(a) for a in A])
        iu, ju = np.triu_indices(nc, 1)
        self.cache[armset] = dict(A=A, ai=ai, nc=nc, combos=combos, L1=L1, L2=L2, karm=karm,
                                  pairs=pairs, II=II, JJ=JJ, S=S, sim_pairs=sim_pairs,
                                  q2=q2, q3=q3, pair_cls=pair_cls, RPERM=RPERM, cw=cw,
                                  chroms=chroms, iu=iu, ju=ju,
                                  ncls=np.array([(cls_pair == c).sum() for c in range(3)]))
        return self.cache[armset]

    def matrix(self, mask, st):
        M = np.zeros((len(self.labels), len(self.labels)))
        for k in np.nonzero(mask & self.wfin & st["karm"])[0]:
            v = self.B1[k] * self.B2[k]
            i, j = st["L1"][k], st["L2"][k]
            M[i, j] += v; M[j, i] += v
        for i, a in enumerate(self.labels):
            for j, b in enumerate(self.labels):
                if i != j:
                    M[i, j] /= (self.sz[a] + self.sz[b])
        A = st["A"]; ai = st["ai"]
        C = np.zeros((len(A), len(A)))
        for i, a in enumerate(self.labels):
            if arm(a) not in ai:
                continue
            for j, b in enumerate(self.labels):
                if arm(b) in ai:
                    C[ai[arm(a)], ai[arm(b)]] += M[i, j]
        return C / np.maximum(st["combos"], 1)

    def stats(self, mask, armset, rng_b=None):
        st = self.prep(armset)
        C = self.matrix(mask, st)
        c = C[st["II"], st["JJ"]]
        rho = spear(st["sim_pairs"], c)
        rc = rankdata(c); rc = rc - rc.mean()
        norm = np.sqrt((rc * rc).sum())
        if norm > 0:
            null = st["RPERM"] @ (rc / norm)
            p_perm = (1 + (null >= rho - 1e-12 * abs(rho)).sum()) / (1 + self.nperm)
        else:
            p_perm = 1.0
        blo = bhi = np.nan
        if rng_b is not None:
            nc = st["nc"]; iu = st["iu"]; ju = st["ju"]; chroms = st["chroms"]; S = st["S"]
            boot = np.empty(self.nboot)
            for t in range(self.nboot):
                idx = rng_b.integers(0, nc, nc)
                sb = S[np.ix_(idx, idx)]; cb = C[np.ix_(idx, idx)]
                m = (chroms[idx][iu] != chroms[idx][ju]) & ~np.isnan(sb[iu, ju])
                boot[t] = spear(sb[iu, ju][m], cb[iu, ju][m]) if m.sum() > 2 else np.nan
            if np.isfinite(boot).sum() > 0:
                blo, bhi = np.percentile(boot[np.isfinite(boot)], [2.5, 97.5])
        # B/W on the arm-pair matrix with the 754-seed partition
        cw = st["cw"]
        wmask = (st["II"] < st["JJ"]) & np.array([cw[i] is not None and cw[i] == cw[j]
                                                  for i, j in zip(st["II"], st["JJ"])])
        BW = float(c[~wmask].mean() / c[wmask].mean()) if wmask.any() and c[wmask].mean() > 0 else np.nan
        kept = np.array([(mask & (st["pair_cls"] == k)).sum() for k in range(3)])
        return dict(rho=rho, p_perm=p_perm, boot_lo=blo, boot_hi=bhi, BW=BW,
                    n_empty_pairs=int((c == 0).sum()),
                    n_arms_no_contact=int(sum(1 for i in range(st["nc"]) if C[i].sum() == 0)),
                    n_kept_low=int(kept[0]), n_kept_third=int(kept[1]), n_kept_top=int(kept[2]),
                    C=C)

    def steps(self):
        E = self.inside
        RD = self.readable
        ed10 = RD & (self.edits <= 10)
        nov = ~self.overlap
        nocp = ~self.iscopy
        mq2 = self.mapq >= 2
        mg = self.margin
        return [
            ("pub_bins_all", np.ones(len(self.P), bool)),
            ("ex_all", E),
            ("ex_readable", E & RD),
            ("ex_mapq2", E & mq2),
            ("ex_edits10", E & RD & (self.edits <= 10)),
            ("ex_nooverlap", E & RD & (self.edits <= 10) & nov),
            ("ex_nocopies", E & RD & (self.edits <= 10) & nov & nocp),
            ("ex_margin0", E & RD & (self.edits <= 10) & nov & nocp & (mg >= 0)),
            ("ex_margin1", E & RD & (self.edits <= 10) & nov & nocp & (mg >= 1)),
            ("ex_margin2", E & RD & (self.edits <= 10) & nov & nocp & (mg >= 2)),
            ("ex_margin3", E & RD & (self.edits <= 10) & nov & nocp & (mg >= 3)),
            ("ex_margin9", E & RD & (self.edits <= 10) & nov & nocp & (mg >= 9)),
            ("ex_mapq2_edits10", E & mq2 & RD & (self.edits <= 10)),
            ("ex_mapq2_nooverlap", E & mq2 & RD & (self.edits <= 10) & nov),
            ("ex_mapq2_margin0", E & mq2 & RD & (self.edits <= 10) & nov & nocp & (mg >= 0)),
            ("ex_mapq2_margin1", E & mq2 & RD & (self.edits <= 10) & nov & nocp & (mg >= 1)),
            ("ex_mapq2_margin2", E & mq2 & RD & (self.edits <= 10) & nov & nocp & (mg >= 2)),
            ("ex_mapq2_margin3", E & mq2 & RD & (self.edits <= 10) & nov & nocp & (mg >= 3)),
            ("ex_mapq2_margin9", E & mq2 & RD & (self.edits <= 10) & nov & nocp & (mg >= 9)),
            ("ex_f_mapq2_alone", E & mq2),
            ("ex_f_edits10_alone", E & RD & (self.edits <= 10)),
            ("ex_f_nooverlap_alone", E & RD & nov),
            ("ex_f_nocopies_alone", E & RD & nocp),
            ("ex_f_margin0_alone", E & RD & (mg >= 0)),
            ("ex_f_margin1_alone", E & RD & (mg >= 1)),
            ("ex_f_margin2_alone", E & RD & (mg >= 2)),
            ("ex_f_margin3_alone", E & RD & (mg >= 3)),
            ("ex_f_margin9_alone", E & RD & (mg >= 9)),
        ]

    def run(self, armsets, do_boot=True, only_steps=None):
        rows = []
        for armset in armsets:
            st = self.prep(armset)
            rng_b = np.random.default_rng(self.seed + 1) if do_boot else None
            for name, mask in self.steps():
                if only_steps and name not in only_steps:
                    continue
                r = self.stats(mask, armset, rng_b=rng_b)
                rows.append(dict(
                    genome=self.G, res=self.r, armset=armset, step=name,
                    pairs_universe=len(self.P),
                    pairs_step=int((mask & st["karm"]).sum()),
                    pairs_weight=int((mask & st["karm"] & self.wfin).sum()),
                    n_arms=st["nc"], n_pairs=len(st["pairs"]),
                    rho=r["rho"], p_perm=r["p_perm"], boot_lo=r["boot_lo"], boot_hi=r["boot_hi"],
                    BW_754=r["BW"], n_empty_pairs=r["n_empty_pairs"],
                    n_arms_no_contact=r["n_arms_no_contact"],
                    cls_pairs_low=int(st["ncls"][0]), cls_pairs_third=int(st["ncls"][1]),
                    cls_pairs_top=int(st["ncls"][2]),
                    kept_low=r["n_kept_low"], kept_third=r["n_kept_third"], kept_top=r["n_kept_top"]))
                print(f"{self.G} {self.r} set{armset} {name}: step {rows[-1]['pairs_step']} "
                      f"weight {rows[-1]['pairs_weight']} rho {r['rho']:.6g} p {r['p_perm']:.4g} "
                      f"boot [{r['boot_lo']:.3g},{r['boot_hi']:.3g}] empty {r['n_empty_pairs']}", flush=True)
        return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome", default="CHM13")
    ap.add_argument("--res", type=int, default=50000)
    ap.add_argument("--armsets", default="0,1,2,3,4")
    ap.add_argument("--nperm", type=int, default=10000)
    ap.add_argument("--nboot", type=int, default=2000)
    ap.add_argument("--steps", default="")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    s = Series(a.genome, a.res, nperm=a.nperm, nboot=a.nboot)
    rows = s.run([int(x) for x in a.armsets.split(",") if x != ""],
                 do_boot=a.nboot > 0, only_steps=set(a.steps.split(",")) if a.steps else None)
    out = a.out or f"{OUTDIR}/bridge_rows_{a.genome}_{a.res}.tsv"
    hdr = list(rows[0].keys())
    with open(out, "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in hdr) + "\n")
    print("wrote", out)


if __name__ == "__main__":
    main()
