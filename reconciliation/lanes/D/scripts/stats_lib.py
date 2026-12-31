#!/usr/bin/env python3
"""Shared statistical utilities for Lane D (PHR contact reconciliation).

Statistics on arm-level matrices:
  Mantel/Spearman, partial Mantel, B/W, Poisson log-linear models (optional per-arm
  effects, covariates, exposure offsets, similarity classes or continuous similarity).
Also arm metadata and pair-frame construction for CHM13/HG002 and the six-genome tables.
"""
from __future__ import annotations
import collections, csv, gzip, itertools, json, math, re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata

ROOT = "/home/erikg/phrs"
MOO = "/moosefs/guarracino/HPRCv2/PHR_III"
FB = f"{MOO}/simhic_final33/flank_bridge"
DIST_FINAL33 = f"{ROOT}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
ASSIGN_K15 = f"{ROOT}/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"
ARMSETS = f"{ROOT}/data/audit_sources/flank_bridge/armsets_phrflank.tsv"
CYTO = f"{FB}/data_fb/cov/chm13v2.0_cytobands_allchrs.bed"
STRIP = ("_MATERNAL", "_PATERNAL", "_HAP1", "_HAP2")
ACRO_P = {"chr13_p", "chr14_p", "chr15_p", "chr21_p", "chr22_p"}
SEX_CHR = {"chrX", "chrY"}


def arm_of(a: str) -> str:
    for s in STRIP:
        a = a.replace(s, "")
    return a


def chrom_of(a: str) -> str:
    return a.rsplit("_", 1)[0]


def load_dist(path: str = DIST_FINAL33):
    rows = [r for r in csv.reader(open(path), delimiter="\t")]
    cols = [c for c in rows[0] if c]
    D = {(r[0], c): float(v) for r in rows[1:] for c, v in zip(cols, r[1:])}
    return D, [r[0] for r in rows[1:]]


def load_communities(path: str = ASSIGN_K15):
    out = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        k = r.get("ChromArm") or r.get("arm")
        v = r.get("Community") or r.get("community")
        out[arm_of(k)] = v
    return out


def load_clean_sets():
    out = collections.defaultdict(set)
    for r in csv.DictReader(open(ARMSETS), delimiter="\t"):
        if r.get("excluded_100pct") == "1":
            out[r["genome"]].add(r["arm"])
    return out


def read_matrix(path: str):
    rows = [r for r in csv.reader(open(path), delimiter="\t")]
    labs = [r[0] for r in rows[1:]]
    M = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
    return labs, M


def chrom_sizes():
    sz = collections.Counter()
    for l in open(CYTO):
        f = l.split("\t")
        sz[f[0]] = max(sz[f[0]], int(f[2]))
    return dict(sz)


def arm_metadata(genome: str):
    """arm -> dict of covariates. PHR/flank lengths from final33 null domains; number of ends
    (haplotype copies) from windows.tsv."""
    win = f"{FB}/data_fb/{genome}.windows.tsv"
    rows = list(csv.DictReader(open(win), delimiter="\t"))
    nends = collections.Counter()
    for r in rows:
        nends[arm_of(r["end"])] += 1
    acc = collections.defaultdict(lambda: dict(phr=[], flank=[], chrom=None, suffix=None))
    domp = f"{ROOT}/data/audit_sources/contact_methods/final33/{'chm13' if genome == 'CHM13' else 'hg002' if genome == 'HG002' else genome}_null.domains.tsv"
    if __import__("os").path.exists(domp):
        for r in csv.DictReader(open(domp), delimiter="\t"):
            a = arm_of(r["end"])
            acc[a]["chrom"] = re.match(r"(chr[0-9XYM]+)", r["chrom"]).group(1)
            acc[a]["suffix"] = a[-1]
            acc[a]["phr"].append(int(r["phr_end"]) - int(r["phr_start"]))
            acc[a]["flank"].append(int(r["flank_end"]) - int(r["flank_start"]))
    else:
        for a, n in nends.items():
            acc[a]["chrom"] = chrom_of(a); acc[a]["suffix"] = a[-1]
            acc[a]["phr"].append(100000); acc[a]["flank"].append(100000)
    for a in list(acc):
        if not acc[a]["phr"]:
            acc[a]["phr"] = [100000]; acc[a]["flank"] = [100000]
        if acc[a]["chrom"] is None:
            acc[a]["chrom"] = chrom_of(a); acc[a]["suffix"] = a[-1]
    sizes = chrom_sizes()
    covpath = f"{FB}/data_fb/cov/{'chm13' if genome == 'CHM13' else 'hg002' if genome == 'HG002' else genome}.armcov_rep.tsv"
    cov = {}
    if __import__("os").path.exists(covpath):
        for r in csv.DictReader(open(covpath), delimiter="\t"):
            cov[arm_of(r["arm"])] = dict(compartment=float(r["compartment"]), alu=float(r["alu"]), l1=float(r["l1"]))
    out = {}
    for a, v in acc.items():
        c = v["chrom"]
        cv = cov.get(a, dict(compartment=np.nan, alu=np.nan, l1=np.nan))
        out[a] = dict(arm=a, chrom=c, suffix=v["suffix"], acro_p=int(a in ACRO_P),
                      sex=int(c in SEX_CHR), kind=("acro_p" if a in ACRO_P else
                                                   ("sex_p" if c in SEX_CHR and a.endswith("_p") else
                                                    ("sex_q" if c in SEX_CHR and a.endswith("_q") else
                                                     ("auto_p" if a.endswith("_p") else "auto_q")))),
                      chrom_size=int(sizes.get(c, 0)), n_ends=int(nends.get(a, 1)),
                      phr_len=float(np.median(v["phr"])), flank_len=float(np.median(v["flank"])),
                      compartment=cv["compartment"], alu=cv["alu"], l1=cv["l1"])
    return out


def global_class_cuts(D, Dall=None):
    """q50, q75 of 1-D over inter-chromosomal arm pairs with S>0, as fb_pois.py."""
    if Dall is None:
        Dall = sorted({a for a, _ in D})
    pos = [1 - D[(a, b)] for a, b in itertools.combinations(Dall, 2)
           if chrom_of(a) != chrom_of(b) and (a, b) in D and 1 - D[(a, b)] > 0]
    q2, q3 = np.quantile(pos, [.5, .75])
    return float(q2), float(q3)


def pair_frame(genome, config, matrix_path, D, comm, meta=None, qcuts=None,
               only_shared=False):
    """Inter-chromosomal arm-pair table for one matrix.

    Columns: arm_a, arm_b, chrom_a, chrom_b, contact, similarity, same_community,
    classes, covariates, and arm-pair properties. qcuts default = global positive-similarity
    quantiles of the 41-arm final33 similarity matrix.
    """
    if meta is None:
        meta = arm_metadata(genome)
    if qcuts is None:
        qcuts = global_class_cuts(D)
    q2, q3 = qcuts
    labs, C = read_matrix(matrix_path)
    labs = [arm_of(a) for a in labs]
    C = (C + C.T) / 2.0
    np.fill_diagonal(C, 0.0)
    rows = []
    known_arms = {k[0] for k in D}
    for i, a in enumerate(labs):
        if a not in meta or a not in known_arms:
            continue
        for j in range(i + 1, len(labs)):
            b = labs[j]
            if b not in meta or b not in known_arms:
                continue
            if chrom_of(a) == chrom_of(b):
                continue
            if (a, b) not in D:
                continue
            S = 1.0 - D[(a, b)]
            if only_shared and S <= 0:
                continue
            ma, mb = meta[a], meta[b]
            rows.append(dict(
                genome=genome, config=config, arm_a=a, arm_b=b,
                chrom_a=ma["chrom"], chrom_b=mb["chrom"],
                contact=float(C[i, j]), similarity=float(S),
                same_community=int(comm.get(a) is not None and comm.get(a) == comm.get(b)),
                q2=q2, q3=q3,
                top=int(S > q3), third=int((S > q2) and (S <= q3)),
                low=int(S <= q2),
                same_type=int(ma["suffix"] == mb["suffix"]),
                acro_count=int(ma["acro_p"] + mb["acro_p"]),
                sex_count=int(ma["sex"] + mb["sex"]),
                abs_log_chrom_size=abs(math.log10(max(ma["chrom_size"], 1) / max(mb["chrom_size"], 1))),
                sum_log_chrom_size=math.log10(max(ma["chrom_size"], 1)) + math.log10(max(mb["chrom_size"], 1)),
                sum_log_phr_len=math.log10(max(ma["phr_len"], 1)) + math.log10(max(mb["phr_len"], 1)),
                abs_log_phr_len=abs(math.log10(max(ma["phr_len"], 1) / max(mb["phr_len"], 1))),
                sum_compartment=ma["compartment"] + mb["compartment"],
                abs_compartment=abs(ma["compartment"] - mb["compartment"]),
                sum_alu=ma["alu"] + mb["alu"],
                abs_alu=abs(ma["alu"] - mb["alu"]),
                sum_l1=ma["l1"] + mb["l1"],
                abs_l1=abs(ma["l1"] - mb["l1"]),
                n_ends_a=ma["n_ends"], n_ends_b=mb["n_ends"],
                flank_a=ma["flank_len"], flank_b=mb["flank_len"],
            ))
    df = pd.DataFrame(rows)
    if len(df) == 0:
        return df
    # pair row sums / contact propensity (inter-chrom distinct arms of the present arm set)
    arms = sorted(set(df.arm_a) | set(df.arm_b))
    deg = {a: 0.0 for a in arms}
    for a, b, y in zip(df.arm_a, df.arm_b, df.contact):
        deg[a] += y; deg[b] += y
    df["prop_a"] = [deg[a] for a in df.arm_a]
    df["prop_b"] = [deg[b] for a in df.arm_b]
    with np.errstate(divide="ignore"):
        df["log_prop_sum"] = np.where((df.prop_a > 0) & (df.prop_b > 0),
                                      np.log10(df.prop_a) + np.log10(df.prop_b), np.nan)
        df["log_prop_absdiff"] = np.where((df.prop_a > 0) & (df.prop_b > 0),
                                          np.abs(np.log10(df.prop_a) - np.log10(df.prop_b)), np.nan)
    # class cuts per config (positive similarity pairs of this arm pair set)
    pos = df.loc[df.similarity > 0, "similarity"].values
    if len(pos) >= 4:
        c2, c3 = np.quantile(pos, [.5, .75])
    else:
        c2, c3 = q2, q3
    df["q2_config"] = float(c2); df["q3_config"] = float(c3)
    df["top_cfg"] = (df.similarity > c3).astype(int)
    df["third_cfg"] = ((df.similarity > c2) & (df.similarity <= c3)).astype(int)
    df["low_cfg"] = (df.similarity <= c2).astype(int)
    return df


# ------------------------------------------------------------------ GLM
def glm_poisson(X, y, off=None, w=None, ridge=1e-3, maxit=250, tol=1e-9):
    """Poisson / quasi-Poisson IRLS with log link; y can be non-integer weights.

    X must include an intercept column. Returns dict with b, mu, converged, n_iter.
    """
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    n, p = X.shape
    if off is None:
        off = np.zeros(n)
    off = np.asarray(off, float)
    if w is None:
        w = np.ones(n)
    w = np.asarray(w, float)
    # scale the response so the penalty term is negligible at any matrix scale
    # (slopes are exactly invariant to a common positive scale; intercept shifts)
    scale = float(np.sum(w * y) / max(np.sum(w), 1e-300))
    if not np.isfinite(scale) or scale <= 0:
        scale = 1.0
    ys = y / scale
    b = np.zeros(p)
    denom = np.sum(w * np.exp(off))
    if denom <= 0:
        denom = 1e-300
    b[0] = math.log(max(np.sum(w * ys), 1e-12) / denom)
    mu = np.exp(np.clip(X @ b + off, -30, 30))
    for it in range(maxit):
        eta = np.clip(X @ b + off, -30, 30)
        mu = np.exp(eta)
        g = X.T @ (w * (ys - mu)) - ridge * b
        H = (X * (w * mu)[:, None]).T @ X + ridge * np.eye(p)
        try:
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(H, g, rcond=None)[0]
        step = np.clip(step, -2.0, 2.0)
        cur = np.sum(w * (ys * eta - mu)) - 0.5 * ridge * float(b @ b)
        alpha = 1.0
        accepted = False
        for _ in range(20):
            bn = b + alpha * step
            etan = np.clip(X @ bn + off, -30, 30)
            mun = np.exp(etan)
            new = np.sum(w * (ys * etan - mun)) - 0.5 * ridge * float(bn @ bn)
            if new >= cur - 1e-9 * max(1.0, abs(cur)):
                b = bn; accepted = True; break
            alpha *= 0.5
        if not accepted:
            b = b + 1e-3 * step
        if np.max(np.abs(alpha * step)) < tol:
            break
    eta = np.clip(X @ b + off, -30, 30)
    mu = np.exp(eta) * scale
    return dict(b=b, mu=mu, scale=scale, converged=bool(np.max(np.abs(alpha * step)) < 1e-6 or it < maxit - 1),
                n_iter=it + 1)


def build_design(df, covs=(), arm_effects=False, class_mode=None, sim_mode=None,
                 ridge_zscore=True):
    """Return (X, names, info). class_mode: None, 'top_third', 'top_only';
    sim_mode: None, 'std', 'raw'. Covariates are z-scored if continuous."""
    n = len(df)
    cols = [np.ones(n)]
    names = ["intercept"]
    cont = ["abs_log_chrom_size", "sum_log_chrom_size", "sum_log_phr_len", "abs_log_phr_len",
            "abs_compartment", "abs_alu", "abs_l1", "sum_compartment", "sum_alu", "sum_l1",
            "log_prop_sum", "log_prop_absdiff"]
    for c in covs:
        v = df[c].astype(float).values
        if c in cont and ridge_zscore:
            sd = np.std(v)
            v = (v - np.mean(v)) / (sd if sd > 0 else 1.0)
        cols.append(v); names.append(c)
    arm_names = []
    if arm_effects:
        arms = sorted(set(df.arm_a) | set(df.arm_b))
        # drop the arm with the largest total contact as reference for identifiability
        deg = {a: 0.0 for a in arms}
        for a, b, y in zip(df.arm_a, df.arm_b, df.contact):
            deg[a] += y; deg[b] += y
        ref = max(arms, key=lambda a: deg[a])
        arm_names = [a for a in arms if a != ref]
        for a in arm_names:
            cols.append(((df.arm_a.values == a).astype(float) + (df.arm_b.values == a).astype(float)))
            names.append("arm:" + a)
    sim_info = {}
    if class_mode == "top_third":
        cols.append(df["top"].astype(float).values); names.append("top")
        cols.append(df["third"].astype(float).values); names.append("third")
        sim_info = dict(top_col=len(names) - 2, third_col=len(names) - 1)
    elif class_mode == "top_only":
        cols.append(df["top"].astype(float).values); names.append("top")
        sim_info = dict(top_col=len(names) - 1)
    elif class_mode == "top_third_cfg":
        cols.append(df["top_cfg"].astype(float).values); names.append("top_cfg")
        cols.append(df["third_cfg"].astype(float).values); names.append("third_cfg")
        sim_info = dict(top_col=len(names) - 2, third_col=len(names) - 1)
    elif class_mode == "community":
        cols.append(df["same_community"].astype(float).values); names.append("same_community")
        sim_info = dict(com_col=len(names) - 1)
    if sim_mode is not None:
        v = df["similarity"].astype(float).values
        if sim_mode == "std":
            sd = np.std(v); v = (v - np.mean(v)) / (sd if sd > 0 else 1.0)
        cols.append(v); names.append("sim_" + sim_mode)
        sim_info = dict(sim_col=len(names) - 1, sim_sd=float(np.std(df["similarity"].values)),
                        sim_mean=float(np.mean(df["similarity"].values)))
    X = np.column_stack(cols)
    info = dict(names=names, arm_names=arm_names, sim=sim_info, n=n)
    return X, names, info


# ------------------------------------------------------------------ statistics
def mantel_stats(df, nperm=2000, seed=20261230, kind_perm=False):
    """Spearman Mantel rho, arm-label permutation p (or within-arm-kind permutation),
    arm bootstrap and chromosome-block bootstrap CIs."""
    s = df.similarity.values
    c = df.contact.values
    rho = float(spearmanr(s, c)[0]) if len(df) > 2 else float("nan")
    arms = sorted(set(df.arm_a) | set(df.arm_b))
    n = len(arms)
    ai = {a: i for i, a in enumerate(arms)}
    S = np.zeros((n, n)); Cm = np.zeros((n, n)); ok = np.zeros((n, n), bool)
    for a, b, sv, cv in zip(df.arm_a, df.arm_b, s, c):
        i, j = ai[a], ai[b]
        S[i, j] = S[j, i] = sv; Cm[i, j] = Cm[j, i] = cv; ok[i, j] = ok[j, i] = True
    chroms = np.array([chrom_of(a) for a in arms])
    iu, ju = np.triu_indices(n, 1)
    base_mask = ok[iu, ju] & (chroms[iu] != chroms[ju])
    sr = rankdata(s); cr = rankdata(c)
    sr = (sr - sr.mean()) / sr.std(); cr = (cr - cr.mean()) / cr.std()

    def rho_from_idx(idx):
        m_ = len(idx)
        iu_, ju_ = np.triu_indices(m_, 1)
        ss = S[np.ix_(idx, idx)]; cc = Cm[np.ix_(idx, idx)]
        ch = chroms[idx]
        m = (ch[iu_] != ch[ju_]) & ok[np.ix_(idx, idx)][iu_, ju_]
        if m.sum() < 3:
            return np.nan
        x = ss[iu_, ju_][m]; y = cc[iu_, ju_][m]
        return float(spearmanr(x, y)[0])

    rng = np.random.default_rng(seed)
    null = np.empty(nperm)
    if not kind_perm:
        for t in range(nperm):
            p = rng.permutation(n)
            ss = S[np.ix_(p, p)]
            x = ss[iu, ju][base_mask]
            null[t] = float(np.corrcoef(rankdata(x), cr)[0, 1])
    else:
        kind = {}
        meta = arm_metadata(df.genome.iloc[0]) if len(df) else {}
        for a in arms:
            kind.setdefault(meta.get(a, {}).get("kind", "other"), []).append(a)
        groups = [sorted(v) for v in kind.values() if len(v) >= 2]
        for t in range(nperm):
            p = np.arange(n)
            for g in groups:
                idx = [ai[a] for a in g]
                p[idx] = rng.permutation(idx)
            ss = S[np.ix_(p, p)]
            x = ss[iu, ju][base_mask]
            null[t] = float(np.corrcoef(rankdata(x), cr)[0, 1])
    p_perm = (1 + int((null >= rho - 1e-12).sum())) / (1 + nperm)
    # arm bootstrap
    nb = 1000
    boot = np.empty(nb)
    for t in range(nb):
        idx = rng.integers(0, n, n)
        boot[t] = rho_from_idx(idx)
    blo, bhi = np.nanpercentile(boot, [2.5, 97.5])
    # chromosome-block bootstrap
    chrom_list = sorted(set(chroms))
    by_chr = {ch: [ai[a] for a, cc in zip(arms, chroms) if cc == ch] for ch in chrom_list}
    cb = np.empty(nb)
    for t in range(nb):
        pick = rng.integers(0, len(chrom_list), len(chrom_list))
        idx = np.array([k for q in pick for k in by_chr[chrom_list[q]]], int)
        cb[t] = rho_from_idx(idx)
    clo, chi = np.nanpercentile(cb, [2.5, 97.5])
    return dict(mantel_rho=rho, mantel_p_perm=p_perm, mantel_null_median=float(np.median(null)),
                mantel_null_lo=float(np.percentile(null, 2.5)), mantel_null_hi=float(np.percentile(null, 97.5)),
                mantel_boot_lo=float(blo), mantel_boot_hi=float(bhi),
                mantel_chromboot_lo=float(clo), mantel_chromboot_hi=float(chi),
                n_arms=n, n_pairs=len(df))


def partial_mantel(df, covs, nperm=0, seed=20261231):
    """Residualize ranks of similarity and contact on covariates (OLS on ranks),
    correlate residuals (Smouse et al. partial Mantel)."""
    d = df.dropna(subset=list(covs)).copy()
    if len(d) < 10:
        return dict(partial_rho=float("nan"), n=len(d))
    s = rankdata(d.similarity.values); c = rankdata(d.contact.values)
    X = np.column_stack([np.ones(len(d))] + [d[c_].astype(float).values for c_ in covs])
    def resid(y, XX):
        beta, *_ = np.linalg.lstsq(XX, y, rcond=None)
        return y - XX @ beta
    rs, rc = resid(s, X), resid(c, X)
    rho = float(np.corrcoef(rs, rc)[0, 1])
    p = float("nan")
    if nperm:
        rng = np.random.default_rng(seed)
        arms = sorted(set(d.arm_a) | set(d.arm_b))
        n = len(arms); ai = {a: i for i, a in enumerate(arms)}
        S = np.zeros((n, n))
        for a, b, sv in zip(d.arm_a, d.arm_b, d.similarity.values):
            S[ai[a], ai[b]] = S[ai[b], ai[a]] = sv
        I = np.array([ai[a] for a in d.arm_a]); J = np.array([ai[b] for b in d.arm_b])
        null = np.empty(nperm)
        for t in range(nperm):
            perm = rng.permutation(n)
            # new similarity for each row is S[perm[I], perm[J]]
            sp = S[np.ix_(perm, perm)][I, J]
            rsp = resid(rankdata(sp), X)
            null[t] = float(np.corrcoef(rsp, rc)[0, 1])
        p = (1 + int((null >= rho - 1e-12).sum())) / (1 + nperm)
        null_lo, null_hi = np.percentile(null, [2.5, 97.5])
    else:
        null_lo = null_hi = float("nan")
    return dict(partial_rho=rho, partial_p_perm=p, n=len(d),
                partial_null_lo=float(null_lo), partial_null_hi=float(null_hi))


def bw_stats(df, nperm=5000, seed=20261232):
    """B/W = mean(between-community contact) / mean(within-community contact),
    community-label permutation p (one-sided lower B/W = within enriched)."""
    c = df.contact.values
    same = df.same_community.values.astype(bool)
    w, bvals = c[same], c[~same]
    bw = float(bvals.mean() / w.mean()) if len(w) and w.mean() > 0 else float("nan")
    # arm-level community labels
    arms = sorted(set(df.arm_a) | set(df.arm_b))
    C = load_communities()
    labs = np.array([C.get(a) for a in arms], dtype=object)
    ai = {a: i for i, a in enumerate(arms)}
    I = np.array([ai[a] for a in df.arm_a]); J = np.array([ai[b] for b in df.arm_b])
    vals = df.contact.values
    rng = np.random.default_rng(seed)
    null = np.empty(nperm)
    for t in range(nperm):
        idx = rng.permutation(len(labs))
        perm = labs[idx]
        same_p = np.array([perm[I[k]] is not None and perm[I[k]] == perm[J[k]] for k in range(len(vals))])
        ww = vals[same_p]
        if len(ww) == 0 or ww.mean() <= 0:
            null[t] = np.nan
        else:
            null[t] = vals[~same_p].mean() / ww.mean()
    p = (1 + int((null <= bw + 1e-12).sum())) / (1 + nperm)
    return dict(BW=bw, within_mean=float(w.mean()), between_mean=float(bvals.mean()),
                n_within=int(len(w)), n_between=int(len(bvals)),
                BW_perm_p=p, BW_perm_lo=float(np.nanpercentile(null, 2.5)),
                BW_perm_hi=float(np.nanpercentile(null, 97.5)))


def fit_model(df, covs=(), arm_effects=False, class_mode=None, sim_mode=None,
              offset_type="none", weights=None, low_only=False, ridge=1e-3):
    """Fit one Poisson GLM on df. offset_type: none, n_ends, flank_len, combos.

    For low_only (dissimilar baseline), the design is built on the full df with the same
    columns/arm reference, then the fit uses only lower-class rows.
    """
    n_all = len(df)
    if offset_type == "none":
        off_all = np.zeros(n_all)
    elif offset_type == "n_ends":
        off_all = np.log(df.n_ends_a.values * df.n_ends_b.values)
    elif offset_type == "flank_len":
        off_all = np.log(df.flank_a.values * df.flank_b.values)
    else:
        raise ValueError(offset_type)
    X_all, names, info = build_design(df, covs=covs, arm_effects=arm_effects,
                                      class_mode=class_mode, sim_mode=sim_mode)
    if low_only:
        if class_mode in ("top_third", "top_only"):
            mask = df.low.values == 1
        elif class_mode == "top_third_cfg":
            mask = df.low_cfg.values == 1
        else:
            mask = np.ones(n_all, bool)
        k = np.where(mask)[0]
    else:
        k = np.arange(n_all)
    X = X_all[k]; y = df.contact.values[k]; off = off_all[k]
    w = None if weights is None else weights(df.iloc[k])
    fit = glm_poisson(X, y, off=off, w=w, ridge=ridge)
    fit.update(X=X, names=names, info=info, d=df.iloc[k].reset_index(drop=True),
               off=off, y=y, w=w, X_full=X_all, off_full=off_all)
    return fit


def fit_and_predict(df, covs=(), arm_effects=True, class_mode="top_third", sim_mode=None,
                    offset_type="none", low_only=False, weights=None, ridge=1e-3):
    fit = fit_model(df, covs=covs, arm_effects=arm_effects, class_mode=class_mode, sim_mode=sim_mode,
                    offset_type=offset_type, weights=weights, low_only=low_only, ridge=ridge)
    mu_full = np.exp(np.clip(fit["X_full"] @ fit["b"] + fit["off_full"], -30, 30)) * fit["scale"]
    return fit, mu_full


def ratio_from_class_fit(fit, mu_full, df, class_mode="top_third"):
    """When the fit contains the class indicators, top_coef/third_coef are exp(beta).
    When it is the dissimilar baseline (no class column), top_ratio/third_ratio are
    observed/predicted totals in those classes."""
    sim = fit["info"].get("sim", {}) or {}
    if class_mode == "top_third":
        mtop = df.top.values == 1
        mthird = df.third.values == 1
        out = dict(top_ratio=float(df.contact.values[mtop].sum() / max(mu_full[mtop].sum(), 1e-300)),
                   third_ratio=float(df.contact.values[mthird].sum() / max(mu_full[mthird].sum(), 1e-300)))
        if "top_col" in sim and "third_col" in sim:
            out["top_coef"] = float(np.exp(fit["b"][sim["top_col"]]))
            out["third_coef"] = float(np.exp(fit["b"][sim["third_col"]]))
        return out
    elif class_mode == "top_only":
        mtop = df.top.values == 1
        out = dict(top_ratio=float(df.contact.values[mtop].sum() / max(mu_full[mtop].sum(), 1e-300)))
        if "top_col" in sim:
            out["top_coef"] = float(np.exp(fit["b"][sim["top_col"]]))
        return out
    elif class_mode == "community":
        if "com_col" in sim:
            return dict(community_coef=float(np.exp(fit["b"][sim["com_col"]])))
        return {}
    return {}


def extract_arm_effects(fit, d):
    """Return Series arm -> centered effect from a fit with arm effects."""
    names = fit["names"]; b = fit["b"]
    arms = sorted(set(d.arm_a) | set(d.arm_b))
    eff = {a: 0.0 for a in arms}
    ref = [a for a in arms if ("arm:" + a) not in names]
    # ref arm dropped; its effect is 0 before centering
    for nm, v in zip(names, b):
        if nm.startswith("arm:"):
            eff[nm[4:]] = float(v)
    vals = np.array(list(eff.values()))
    vals = vals - vals.mean()
    return pd.Series(dict(zip(eff.keys(), vals)))
