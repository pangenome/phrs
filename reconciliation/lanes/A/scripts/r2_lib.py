#!/usr/bin/env python3
"""Lane A round 2 shared definitions: six-genome places contacts, 5-Mb exclusions,
three distance windows (0-100, 100-600, 600-1000 kb), fixed final33 similarity,
50 kb balance weights and fb_m6b matrix normalisation.

Read-level filtering is inherited from the places tables of
`simhic_final33/realdist/neighbours/{G}.places.tsv.gz`: contacts between two different
chromosomes, own edits <= 10, non-overlapping mates, copies removed (neighbour_contacts.py
`table`).  Each distance is the midpoint of the re-aligned read relative to the PHR edge
(re-aligned convention chosen for round 2); `same_direction` is the telomere-direction
agreement of the two mates, `mapq` the minimum re-aligned MAPQ and `margin` the minimum
extra-edit count on the best other chromosome (9 = none with <= 8 extra edits).
"""
import collections, csv, gzip, itertools, math, os, re
import numpy as np
from scipy.stats import rankdata

MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
FB = f"{MOOSE}/simhic_final33/flank_bridge"
NEI = f"{MOOSE}/simhic_final33/realdist/neighbours"
REPO = "/home/erikg/phrs"
GEN = ("CHM13", "HG002", "HG00658", "NA19036", "HG02148", "HG02559")
WINDOWS = {"0-100kb": (0, 100000), "100-600kb": (100000, 600000),
           "600-1000kb": (600000, 1000000)}
STRIP = ("_MATERNAL", "_PATERNAL", "_HAP1", "_HAP2")

BN = lambda c: (re.match(r"chr[0-9XYM]+", c) or [c])[0]
ARM = lambda e: BN(e) + e[-2:]
CH = lambda a: a.rsplit("_", 1)[0]


def fnum(x, nd=10):
    if x is None:
        return "nan"
    try:
        xf = float(x)
    except (TypeError, ValueError):
        return str(x)
    if not np.isfinite(xf):
        return "nan"
    return f"{xf:.{nd}g}"


def spearman(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    x = x[m]; y = y[m]
    if len(x) < 3:
        return float("nan")
    rx = rankdata(x); ry = rankdata(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    d = math.sqrt(float((rx * rx).sum() * (ry * ry).sum()))
    return float((rx * ry).sum() / d) if d > 0 else float("nan")


def load_dist():
    rows = list(csv.reader(open(f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"),
                           delimiter="\t"))
    cols = [c for c in rows[0] if c]
    D = {(r[0], c): float(v) for r in rows[1:] for c, v in zip(cols, r[1:])}
    ALL = [r[0] for r in rows[1:]]
    sim = {(a, b): 1.0 - D[(a, b)] for a in ALL for b in ALL if (a, b) in D}
    pos = [sim[(a, b)] for a, b in itertools.combinations(ALL, 2)
           if CH(a) != CH(b) and sim.get((a, b), 0) > 0]
    q2, q3 = np.quantile(pos, [0.5, 0.75])
    return D, ALL, sim, float(q2), float(q3)


D, DALL, SIM, Q2, Q3 = load_dist()

# 5-Mb PHR exclusions and partial-overlap arms, from the audited armsets table
EXCLUDED = collections.defaultdict(set)
COV_PCT = collections.defaultdict(dict)
for _x in csv.DictReader(open(f"{FB}/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    _g, _a = _x["genome"], _x["arm"]
    COV_PCT[_g][_a] = int(_x["cov_pct"])
    if _x["excluded_100pct"] == "1":
        EXCLUDED[_g].add(_a)
PARTIAL = {g: {a for a, p in COV_PCT[g].items() if 0 < p < 100} for g in GEN}


def sim_class(s):
    return "top" if s > Q3 else ("third" if s > Q2 else "low")


class GenomeData:
    """Places contacts and exposures for one genome, over the union of its present arms."""

    def __init__(self, g, load_contacts=True):
        self.g = g
        self.W = list(csv.DictReader(open(f"{FB}/data_fb/{g}.windows.tsv"), delimiter="\t"))
        sizes = {l.split("\t")[0]: int(l.split("\t")[1])
                 for l in open(f"{MOOSE}/HiC/{g}/chrom.sizes")}
        self.fl = {}
        for w in self.W:
            e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
            lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, sizes[c]))
            self.fl[w["end"]] = dict(c=c, e=e, q=q, lo=lo, hi=hi, arm=ARM(w["end"]),
                                     end=w["end"])
        self.ends = [w["end"] for w in self.W]
        self.arms = sorted({self.fl[e]["arm"] for e in self.ends if self.fl[e]["arm"] in DALL})
        self.ai = {a: i for i, a in enumerate(self.arms)}
        self.excluded = set(EXCLUDED[g])
        self.partial = set(PARTIAL[g])
        self.clean = [a for a in self.arms if a not in self.excluded]
        self.sz = {e: self.fl[e]["hi"] - self.fl[e]["lo"] for e in self.ends}
        n = len(self.arms)
        self.combos = np.zeros((n, n), int)
        for i, e1 in enumerate(self.ends):
            for j, e2 in enumerate(self.ends):
                if i != j:
                    a, b = self.fl[e1]["arm"], self.fl[e2]["arm"]
                    if a in self.ai and b in self.ai:
                        self.combos[self.ai[a], self.ai[b]] += 1
        self.pairs = [(i, j) for i, j in itertools.combinations(range(n), 2)
                      if CH(self.arms[i]) != CH(self.arms[j])
                      and (self.arms[i], self.arms[j]) in D]
        self.pair_index = {}
        for k, (i, j) in enumerate(self.pairs):
            self.pair_index[(i, j)] = k
            self.pair_index[(j, i)] = k
        self.sim = np.array([SIM[(self.arms[i], self.arms[j])] for i, j in self.pairs], float)
        self.div = np.array([max(self.combos[i, j], 1) for i, j in self.pairs], float)
        self.nh = collections.Counter(ARM(e) for e in self.ends)
        self.exp_pair = np.array([self.nh[self.arms[i]] * self.nh[self.arms[j]]
                                  for i, j in self.pairs], float)
        self.cls = np.array([sim_class(s) for s in self.sim])
        self.Wt = {}
        with gzip.open(f"{FB}/data_fb/{g}_50000_bins.tsv.gz", "rt") as f:
            for l in f:
                fld = l.rstrip("\n").split("\t")
                if fld[0] == "chrom":
                    continue
                self.Wt[(fld[0], int(fld[1]))] = (
                    float(fld[3]) if fld[3] not in ("", "nan", "NaN") else np.nan)
        self.contact = {}
        self.placed_ends = {}
        if load_contacts:
            self._load_places()

    def _load_places(self):
        # per-contact arrays over pair indices in self.pairs; plus per-arm placed end counts
        dt = np.dtype([("k", int), ("dir", int), ("mq", int), ("mg", int),
                       ("fin", bool), ("w", float)])
        rec = {wn: [] for wn in WINDOWS}
        pe = {wn: collections.Counter() for wn in WINDOWS}
        with gzip.open(f"{NEI}/{self.g}.places.tsv.gz", "rt") as f:
            for x in csv.DictReader(f, delimiter="\t"):
                ea, eb = x["end_a"], x["end_b"]
                if ea not in self.fl or eb not in self.fl:
                    continue
                a, b = self.fl[ea]["arm"], self.fl[eb]["arm"]
                da, db = int(x["distance_a"]), int(x["distance_b"])
                wnd = None
                for wn, (lo, hi) in WINDOWS.items():
                    if lo <= da < hi and lo <= db < hi:
                        wnd = wn
                        break
                if wnd is None:
                    continue
                if a in self.ai:
                    pe[wnd][a] += 1
                if b in self.ai:
                    pe[wnd][b] += 1
                if a not in self.ai or b not in self.ai:
                    continue
                k = self.pair_index.get((self.ai[a], self.ai[b]))
                if k is None:
                    continue
                f1 = self.fl[ea]; f2 = self.fl[eb]
                p1 = f1["e"] - da if f1["q"] else f1["e"] + da
                p2 = f2["e"] - db if f2["q"] else f2["e"] + db
                w1 = self.Wt.get((f1["c"], ((p1 - 1) // 50000) * 50000), np.nan)
                w2 = self.Wt.get((f2["c"], ((p2 - 1) // 50000) * 50000), np.nan)
                fin = not (np.isnan(w1) or np.isnan(w2))
                w = w1 * w2 / (self.sz[ea] + self.sz[eb]) if fin else 0.0
                rec[wnd].append((k, 1 if x["same_direction"] == "1" else 0,
                                 int(x["mapq"]), min(int(x["other_a"]), int(x["other_b"])),
                                 fin, w))
        for wn in WINDOWS:
            self.contact[wn] = (np.array(rec[wn], dtype=dt) if rec[wn]
                                else np.array([], dtype=dt))
            self.placed_ends[wn] = pe[wn]

    def arm_set(self, name):
        clean = self.clean
        if name == "all":
            return list(self.arms)
        if name == "clean":
            return list(clean)
        if name == "clean_noXq":
            return [a for a in clean if a not in ("chrX_q", "chrY_q")]
        if name == "clean_no5q":
            return [a for a in clean if a != "chr5_q"]
        if name == "clean_noPartial":
            return [a for a in clean if a not in self.partial]
        if name == "clean_noXq_noPartial":
            return [a for a in clean if a not in ("chrX_q", "chrY_q") and a not in self.partial]
        raise ValueError(name)

    def view(self, arms_sel):
        sel = set(arms_sel)
        keep = np.array([self.arms[i] in sel and self.arms[j] in sel
                         for i, j in self.pairs], bool)
        idx = np.nonzero(keep)[0]
        local = -np.ones(len(self.pairs), int)
        local[idx] = np.arange(len(idx))
        return dict(arms=arms_sel, sel=sel, keep=keep, idx=idx, local=local,
                    n_pairs=len(idx), sim=self.sim[idx], exp=self.exp_pair[idx],
                    cls=self.cls[idx], div=self.div[idx])

    @staticmethod
    def _mask(arr, cond):
        if cond is None:
            return np.ones(len(arr), bool)
        return cond(arr)

    def stats(self, vw, wn, cond=None):
        """Counts, zero structure, weighted/count Mantel rhos and class rate ratios
        for one genome, window, arm set and contact mask."""
        arr = self.contact[wn]
        loc = vw["local"]
        m = self._mask(arr, cond)
        if len(arr):
            m = m & (loc[arr["k"]] >= 0)
            ak = loc[arr["k"][m]]
            fin = arr["fin"][m]
            w = arr["w"][m]
        else:
            ak = np.array([], int); fin = np.array([], bool); w = np.array([], float)
        n_pairs = vw["n_pairs"]
        C_raw = np.bincount(ak, minlength=n_pairs).astype(float)
        wsum = np.bincount(ak[fin], weights=w[fin], minlength=n_pairs)
        M = wsum / vw["div"]
        sim = vw["sim"]; exp = vw["exp"]; cls = vw["cls"]
        nz_w = M > 0; nz_c = C_raw > 0
        out = dict(
            n_arm_pairs=n_pairs,
            n_contacts_pass=int(len(ak)),
            n_contacts_weight=int(fin.sum()),
            n_nonzero_weighted=int(nz_w.sum()),
            n_nonzero_count=int(nz_c.sum()),
            zero_pairs_weighted=int(n_pairs - nz_w.sum()),
            zero_pairs_count=int(n_pairs - nz_c.sum()),
            occupancy_weighted=(float(nz_w.sum()) / n_pairs if n_pairs else float("nan")),
            occupancy_count=(float(nz_c.sum()) / n_pairs if n_pairs else float("nan")),
            rho_weighted_full=spearman(sim, M),
            rho_weighted_nonzero=spearman(sim[nz_w], M[nz_w]),
            rho_count_full=spearman(sim, C_raw),
            rho_count_nonzero=spearman(sim[nz_c], C_raw[nz_c]),
        )
        rate = {}
        for c in ("low", "third", "top"):
            mc = cls == c
            tot_e = float(exp[mc].sum())
            rate[c] = (float(C_raw[mc].sum()) / tot_e) if tot_e > 0 else float("nan")
            out[f"n_contacts_{c}"] = int(C_raw[mc].sum())
            out[f"exposure_{c}"] = tot_e
        out["rate_low"] = rate["low"]; out["rate_third"] = rate["third"]
        out["rate_top"] = rate["top"]
        out["ratio_top_low"] = (rate["top"] / rate["low"]
                                if rate.get("low", 0) and np.isfinite(rate["low"]) and rate["low"] > 0
                                else float("nan"))
        out["ratio_third_low"] = (rate["third"] / rate["low"]
                                  if rate.get("low", 0) and np.isfinite(rate["low"]) and rate["low"] > 0
                                  else float("nan"))
        out["_M"] = M; out["_C"] = C_raw
        return out

    def expose_arrays(self, vw, wn, cond=None):
        """Return (sim, weighted matrix, raw count matrix, exposure, class) for a view."""
        arr = self.contact[wn]
        loc = vw["local"]
        m = self._mask(arr, cond)
        if len(arr):
            m = m & (loc[arr["k"]] >= 0)
            ak = loc[arr["k"][m]]
            fin = arr["fin"][m]
            w = arr["w"][m]
        else:
            ak = np.array([], int); fin = np.array([], bool); w = np.array([], float)
        vw_n = dict(vw)
        # for aggregates: local counts
        C_raw = np.bincount(ak, minlength=vw["n_pairs"]).astype(float)
        M = np.bincount(ak[fin], weights=w[fin], minlength=vw["n_pairs"]) / vw["div"]
        return vw["sim"], M, C_raw, vw["exp"], vw["cls"]
