#!/usr/bin/env python3
"""Build arm-level contact matrices for Lane D on one pair universe at a time.

Outputs (tables/matrices/):
  <genome>_<config>.tsv         arm x arm contact matrix
  <genome>_<config>.meta.json   provenance / counts / gate values

Configs for CHM13 and HG002 (Hi-C 50 kb):
  pub50_all           original published flank matrix (50 kb bins overlapping the 100 kb flank)
  pub50_clean         same, restricted to arms whose 100 kb flank is 100% PHR (clean arm set)
  ex_all              exact 100 kb window, all arms, weighted as fb_series.py (no filters)
  ex_m3               exact 100 kb window, all arms, own edits<=10, no overlaps, no copies, margin>=3
  exclean_all         exact 100 kb window, clean arms, no filters
  exclean_mapq2       exact 100 kb window, clean arms, MAPQ>=2 only
  exclean_m3          exact 100 kb window, clean arms, cumulative margin>=3
  exclean_m9          exact 100 kb window, clean arms, cumulative margin>=9
  exclean_mapq2_m3    exact 100 kb window, clean arms, MAPQ>=2 + cumulative margin>=3
Count configs from places (raw contacts, no balance weights, as fb_pois.py):
  cnt_<window>_<armset>_m<margin>   window in {0-100kb,100-600kb}, armset in {all,main,noXY},
                                    margin in {1,2,3,9}
  cnt_<window>_<armset>_m<margin>_mq2   MAPQ>=2 variant for 0-100kb/100-600kb (places mapq column)
  pub50_all_haplotype  original matrix at its native label level (77 HG002 labels; 38 CHM13)
"""
import collections, csv, gzip, itertools, json, os, sys
import numpy as np

ROOT = "/home/erikg/phrs"
MOO = "/moosefs/guarracino/HPRCv2/PHR_III"
FB = f"{MOO}/simhic_final33/flank_bridge"
NB = f"{MOO}/simhic_final33/realdist/neighbours"
OUT = f"{ROOT}/reconciliation/lanes/D/tables/matrices"
sys.path.insert(0, f"{FB}/scripts")
from contact_copies import copies  # noqa: E402

os.makedirs(OUT, exist_ok=True)

GENOMES = ("CHM13", "HG002")
STRIP = ("_MATERNAL", "_PATERNAL", "_HAP1", "_HAP2")
def arm_of(a):
    for s in STRIP:
        a = a.replace(s, "")
    return a
chrom_of = lambda a: a.rsplit("_", 1)[0]


def load_dist(path=f"{ROOT}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"):
    rows = [r for r in csv.reader(open(path), delimiter="\t")]
    cols = [c for c in rows[0] if c]
    D = {(r[0], c): float(v) for r in rows[1:] for c, v in zip(cols, r[1:])}
    return D, [r[0] for r in rows[1:]]


def read_matrix(path):
    rows = [r for r in csv.reader(open(path), delimiter="\t")]
    labs = [r[0] for r in rows[1:]]
    if rows[0][1:len(labs) + 1] != labs:
        # allow an empty first header cell
        if rows[0][1:] != labs:
            raise SystemExit(f"FATAL {path}: rows != cols")
    M = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
    return labs, M


def write_matrix(path, arms, C):
    with open(path, "w") as f:
        f.write("\t" + "\t".join(arms) + "\n")
        for a, r in zip(arms, C):
            f.write(a + "\t" + "\t".join(f"{x:.10g}" for x in r) + "\n")


def collapse(labs, M):
    arms = list(dict.fromkeys(arm_of(a) for a in labs))
    ix = {a: i for i, a in enumerate(arms)}
    A = np.zeros((len(arms), len(arms)))
    N = np.zeros_like(A)
    for i, x in enumerate(labs):
        for j, y in enumerate(labs):
            if i == j:
                continue
            A[ix[arm_of(x)], ix[arm_of(y)]] += M[i, j]
            N[ix[arm_of(x)], ix[arm_of(y)]] += 1
    return arms, A / np.maximum(N, 1)


def clean_arms(g):
    ex = set()
    for r in csv.DictReader(open(f"{ROOT}/data/audit_sources/flank_bridge/armsets_phrflank.tsv"), delimiter="\t"):
        if r["genome"] == g and r["excluded_100pct"] == "1":
            ex.add(r["arm"])
    return ex


def build_series(g, D, Dall):
    """Exact copy of fb_series.py matrix construction for the requested masks/armsets."""
    r = 50000
    binsf = f"{FB}/data_fb/{g}_50000_bins.tsv.gz"
    winf = f"{FB}/data_fb/{g}.windows.tsv"
    readsf = f"{NB}/{g}.reads.tsv.gz"
    placesf = f"{FB}/data_fb/{g}.places.tsv.gz"
    pairsf = f"{FB}/step3/pairs_flank_{g}.v3.tsv.gz"
    Wt = {}
    size = collections.Counter()
    with gzip.open(binsf, "rt") as f:
        for l in f:
            q = l.rstrip("\n").split("\t")
            if q[0] == "chrom":
                continue
            Wt[(q[0], int(q[1]))] = float(q[3]) if q[3] not in ("", "nan", "NaN") else np.nan
            size[q[0]] = max(size[q[0]], int(q[1]) + r)
    W = list(csv.DictReader(open(winf), delimiter="\t"))
    flank = {}
    for w in W:
        e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
        lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, size[c]))
        flank[w["end"]] = (c, lo, hi, {(c, s) for s in range((lo // r) * r, ((hi - 1) // r + 1) * r, r) if (c, s) in Wt})
    labels = [w["end"] for w in W]
    ix = {a: i for i, a in enumerate(labels)}
    RE = collections.defaultdict(dict)
    with gzip.open(readsf, "rt") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            RE[x["read"]][x["end"]] = int(x["edits"])
    PL = {}
    with gzip.open(placesf, "rt") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            PL[x["read"]] = x
    P = []
    with gzip.open(pairsf, "rt") as f:
        for l in f:
            q = l.rstrip("\n").split("\t")
            rd_, e1, c1, p1, e2, c2, p2, mq1, mq2 = q
            b1 = (c1, ((int(p1) - 1) // r) * r)
            b2 = (c2, ((int(p2) - 1) // r) * r)
            if b1 not in flank[e1][3] or b2 not in flank[e2][3]:
                continue
            inside = flank[e1][1] <= int(p1) < flank[e1][2] and flank[e2][1] <= int(p2) < flank[e2][2]
            P.append((rd_, e1, e2, b1, b2, min(int(mq1), int(mq2)), inside))
    _, piece = copies([readsf], {})
    use = {}
    for rd_, e1, e2, b1, b2, mq, ins in P:
        re_ = RE.get(rd_); pl = PL.get(rd_)
        if re_ is not None and pl is not None and max(re_[e1], re_[e2]) <= 10 and min(int(pl["other_a"]), int(pl["other_b"])) >= 3:
            use[(0, rd_)] = [(0, 1)]
    copy, _ = copies([readsf], use)
    m_ed = np.array([max(RE[x[0]][x[1]], RE[x[0]][x[2]]) if x[0] in RE and len(RE[x[0]]) == 2 else -1 for x in P])
    m_mg = np.array([min(int(PL[x[0]]["other_a"]), int(PL[x[0]]["other_b"])) if x[0] in PL else -1 for x in P])
    m_mq = np.array([x[5] for x in P])
    m_ov = np.array([(0, x[0]) in piece for x in P])
    m_cp = np.array([x[0] in copy for x in P])
    m_in = np.array([x[6] for x in P])
    RD = m_ed >= 0
    EX = clean_arms(g)
    rows_pairs = P
    arm_of_end = lambda e: (lambda m: m[0] + e[-2:])(__import__("re").match(r"chr[0-9XYM]+", e))
    Aall = sorted({arm_of_end(w["end"]) for w in W})
    combos_all = np.zeros((len(Aall), len(Aall)), int)
    ai_all = {a: i for i, a in enumerate(Aall)}
    for i, a in enumerate(labels):
        for j, b in enumerate(labels):
            if i != j:
                aa, bb = arm_of_end(a), arm_of_end(b)
                if aa in ai_all and bb in ai_all:
                    combos_all[ai_all[aa], ai_all[bb]] += 1
    sz = {w["end"]: flank[w["end"]][2] - flank[w["end"]][1] for w in W}
    L1 = np.array([ix[x[1]] for x in P])
    L2 = np.array([ix[x[2]] for x in P])
    B1 = np.array([Wt[x[3]] for x in P], float)
    B2 = np.array([Wt[x[4]] for x in P], float)
    wfin = ~(np.isnan(B1) | np.isnan(B2))
    karm_all = np.array([arm_of_end(x[1]) != arm_of_end(x[2]) and chrom_of(arm_of_end(x[1])) != chrom_of(arm_of_end(x[2])) for x in P])

    def matrix(mask, arms_keep):
        M = np.zeros((len(labels), len(labels)))
        for k in np.nonzero(mask & wfin & karm_all)[0]:
            v = B1[k] * B2[k]
            i, j = L1[k], L2[k]
            M[i, j] += v
            M[j, i] += v
        for i, a in enumerate(labels):
            for j, b in enumerate(labels):
                if i != j:
                    M[i, j] /= (sz[a] + sz[b])
        C = np.zeros((len(Aall), len(Aall)))
        for i, a in enumerate(labels):
            aa = arm_of_end(a)
            if aa not in ai_all:
                continue
            for j, b in enumerate(labels):
                bb = arm_of_end(b)
                if bb in ai_all:
                    C[ai_all[aa], ai_all[bb]] += M[i, j]
        C = C / np.maximum(combos_all, 1)
        keep = [ai_all[a] for a in arms_keep]
        return C[np.ix_(keep, keep)]

    all_arms = [a for a in Aall if a in set(Dall)]
    clean = [a for a in all_arms if a not in EX]
    E = m_in
    configs = {
        "ex_all": (E, all_arms),
        "ex_m3": (E & RD & (m_ed <= 10) & ~m_ov & ~m_cp & (m_mg >= 3), all_arms),
        "exclean_all": (E, clean),
        "exclean_mapq2": (E & (m_mq >= 2), clean),
        "exclean_m3": (E & RD & (m_ed <= 10) & ~m_ov & ~m_cp & (m_mg >= 3), clean),
        "exclean_m9": (E & RD & (m_ed <= 10) & ~m_ov & ~m_cp & (m_mg >= 9), clean),
        "exclean_mapq2_m3": (E & (m_mq >= 2) & RD & (m_ed <= 10) & ~m_ov & ~m_cp & (m_mg >= 3), clean),
    }
    out = {}
    for name, (mask, arms_keep) in configs.items():
        C = matrix(mask, arms_keep)
        out[name] = (arms_keep, C, dict(pairs_universe=len(P), pairs_in_window=int((mask & karm_all).sum()),
                                        pairs_weighted=int((mask & karm_all & wfin).sum()),
                                        n_arms=len(arms_keep), n_pairs=len(arms_keep) * (len(arms_keep) - 1) // 2,
                                        n_clean_excluded=sorted(EX)))
    return out, dict(n_pairs_P=len(P), n_labels=len(labels))


def build_pub50(g, D, Dall):
    p = f"{MOO}/pggb_final33/cascade_flank/flank_{g}_hic_50000/{g.lower()}_contact_matrix.tsv"
    labs, M = read_matrix(p)
    arms, C = collapse(labs, M)
    keep = [a for a in arms if a in set(Dall)]
    k = [arms.index(a) for a in keep]
    C = C[np.ix_(k, k)]
    EX = clean_arms(g)
    clean = [a for a in keep if a not in EX]
    kc = [keep.index(a) for a in clean]
    return {"pub50_all": (keep, C, dict(source=p, n_haplotype_labels=len(labs))),
            "pub50_clean": (clean, C[np.ix_(kc, kc)], dict(source=p, n_haplotype_labels=len(labs)))}, \
           {"pub50_all_haplotype": (labs, M, dict(source=p))}


def build_counts(g, D, Dall):
    """Raw arm-pair counts from places.tsv.gz (fb_pois.py row definition), optional MAPQ filter."""
    W = list(csv.DictReader(open(f"{FB}/data_fb/{g}.windows.tsv"), delimiter="\t"))
    NH = collections.Counter()
    for w in W:
        m = __import__("re").match(r"chr[0-9XYM]+", w["chrom"])
        NH[(m[0] if m else "unplaced") + w["end"][-2:]] += 1
    EX = clean_arms(g)
    all_arms = sorted(a for a in set(Dall) if a in NH)
    clean = [a for a in all_arms if a not in EX]
    noXY = [a for a in clean if a not in ("chrX_q", "chrY_q")]
    CONFIG = {"all": all_arms, "main": clean, "noXY": noXY}
    # read all places once
    rows = []
    with gzip.open(f"{FB}/data_fb/{g}.places.tsv.gz", "rt") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            da, db = int(x["distance_a"]), int(x["distance_b"])
            ea, eb = x["end_a"], x["end_b"]
            a = (__import__("re").match(r"chr[0-9XYM]+", ea)[0]) + ea[-2:]
            b = (__import__("re").match(r"chr[0-9XYM]+", eb)[0]) + eb[-2:]
            if chrom_of(a) == chrom_of(b):
                continue
            rows.append((min(int(x["other_a"]), int(x["other_b"])), da, db, a, b, int(x["mapq"])))
    out = {}
    for wn, (lo, hi) in (("0-100kb", (0, 100000)), ("100-600kb", (100000, 600000))):
        for armset, arms in CONFIG.items():
            ai = {a: i for i, a in enumerate(arms)}
            n = len(arms)
            for t in (1, 2, 3, 9):
                for mq_label, mq_min in (("", None), ("_mq2", 2)):
                    if wn == "100-600kb" and mq_label:
                        continue
                    C = np.zeros((n, n))
                    for m, da, db, a, b, mq in rows:
                        if m < t or not (lo <= da < hi and lo <= db < hi):
                            continue
                        if mq_min is not None and mq < mq_min:
                            continue
                        if a in ai and b in ai:
                            C[ai[a], ai[b]] += 1; C[ai[b], ai[a]] += 1
                    out[f"cnt_{wn}_{armset}_m{t}{mq_label}"] = (arms, C,
                        dict(window=wn, armset=armset, margin=t, mapq_min=mq_min, source=f"{FB}/data_fb/{g}.places.tsv.gz",
                             n_contacts=int(C.sum() / 2), n_arm_pairs=n * (n - 1) // 2))
    return out


def main():
    D, Dall = load_dist()
    manifest = []
    for g in GENOMES:
        print(f"building {g}", flush=True)
        pub, pub_hap = build_pub50(g, D, Dall)
        series, sinfo = build_series(g, D, Dall)
        cnt = build_counts(g, D, Dall)
        allcfg = {}
        allcfg.update(pub); allcfg.update(series); allcfg.update(cnt)
        for name, (arms, C, info) in allcfg.items():
            p = f"{OUT}/{g}_{name}.tsv"
            write_matrix(p, arms, C)
            info = dict(info)
            info.update(genome=g, config=name, file=p, n_arms=len(arms))
            with open(f"{OUT}/{g}_{name}.meta.json", "w") as f:
                json.dump(info, f, indent=1, sort_keys=True)
            manifest.append(dict(genome=g, config=name, n_arms=len(arms), file=p))
        for name, (labs, M, info) in pub_hap.items():
            p = f"{OUT}/{g}_{name}.tsv"
            write_matrix(p, labs, M)
            info = dict(info); info.update(genome=g, config=name, file=p, n_arms=len(labs), level="haplotype")
            with open(f"{OUT}/{g}_{name}.meta.json", "w") as f:
                json.dump(info, f, indent=1, sort_keys=True)
            manifest.append(dict(genome=g, config=name, n_arms=len(labs), file=p))
        print(f"  {g}: {len(allcfg)} arm matrices, {len(pub_hap)} haplotype matrices; P pairs {sinfo['n_pairs_P']}", flush=True)
    with open(f"{OUT}/manifest.tsv", "w") as f:
        f.write("genome\tconfig\tn_arms\tfile\n")
        for r in manifest:
            f.write(f"{r['genome']}\t{r['config']}\t{r['n_arms']}\t{r['file']}\n")
    print("wrote", f"{OUT}/manifest.tsv", len(manifest), "matrices")


if __name__ == "__main__":
    main()
