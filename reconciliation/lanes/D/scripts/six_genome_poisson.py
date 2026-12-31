#!/usr/bin/env python3
"""Six-genome flank Poisson count model (Lane D).

Reproduces flank_bridge fb_pois.py exactly (same rows, covariate coding, per-genome arm
effects, exposure log(NH_i*NH_j), top/third similarity classes) and then runs the model
variants needed for the statistical reconciliation:
  - fb_pois_as_written (only |diff compartment, alu, l1| z-scored; same-type and size ratio
    are computed by fb_pois but dropped from its design matrix)
  - cov_full adds same arm suffix, |log10 chrom size ratio|, acro p count, X/Y count,
    log PHR length sum, |log PHR length difference|
  - with/without arm effects; with/without covariates; exposure none vs log(NH_i*NH_j)
  - continuous similarity (per 0.1 and per SD; ratio top vs lower at their mean similarity)
  - binary q75 and q90 class cuts
  - dissimilar baseline fit (arm effects/covariates on lower half only)
  - same-community (B/W) model coefficient on the same count rows
  - arm-effect diagnostics and leave-one-arm-out / leave-one-community-out
Outputs: tables/six_poisson_variants.tsv, tables/six_poisson_diagnostics.tsv,
         tables/six_poisson_arm_effects.tsv, tables/six_poisson_loo.tsv
"""
import collections, csv, gzip, itertools, json, math, os, re, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, rankdata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_lib as sl

ROOT = "/home/erikg/phrs"
MOO = "/moosefs/guarracino/HPRCv2/PHR_III"
FB = f"{MOO}/simhic_final33/flank_bridge"
GEN = ("CHM13", "HG002", "HG00658", "NA19036", "HG02148", "HG02559")
COVS = ("compartment", "alu", "l1")
OUTDIR = f"{ROOT}/reconciliation/lanes/D/tables"
base = lambda c: re.match(r"chr[0-9XYM]+", c)[0]
arm = lambda e: base(e) + e[-2:]

L = [l.rstrip("\n").split("\t") for l in open(f"{ROOT}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv")]
cols = [c for c in L[0] if c]
S = {(x[0], c): 1 - float(v) for x in L[1:] for c, v in zip(cols, x[1:])}
ALL = [x[0] for x in L[1:]]
pos = [S[a, b] for a, b in itertools.combinations(ALL, 2) if base(a) != base(b) and S[a, b] > 0]
q2, q3 = np.quantile(pos, [.5, .75])
EX = collections.defaultdict(set)
for x in csv.DictReader(open(f"{ROOT}/data/audit_sources/flank_bridge/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1":
        EX[x["genome"]].add(x["arm"])
COMM = {}
for x in csv.DictReader(open(f"{ROOT}/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"), delimiter="\t"):
    COMM[re.sub("_MATERNAL|_PATERNAL", "", x["ChromArm"])] = x["Community"]
clen = collections.Counter()
for l in open(f"{FB}/data_fb/cov/chm13v2.0_cytobands_allchrs.bed"):
    f = l.split("\t"); clen[f[0]] = max(clen[f[0]], int(f[2]))


def load_cov(g):
    p = {"CHM13": "chm13", "HG002": "hg002"}.get(g, g) + ".armcov_rep.tsv"
    d = {}
    for x in csv.DictReader(open(f"{FB}/data_fb/cov/{p}"), delimiter="\t"):
        d[re.sub("_MATERNAL|_PATERNAL", "", x["arm"])] = [float(x[c]) for c in COVS]
    return d


COV = {g: load_cov(g) for g in GEN}
PHR_LEN = {}
for g in GEN:
    # median PHR length per arm from the final33 null domains when available, else 100 kb
    domp = f"{ROOT}/data/audit_sources/contact_methods/final33/{'chm13' if g=='CHM13' else 'hg002' if g=='HG002' else g}_null.domains.tsv"
    if os.path.exists(domp):
        acc = collections.defaultdict(list)
        for r in csv.DictReader(open(domp), delimiter="\t"):
            a = re.sub("_MATERNAL|_PATERNAL", "", r["end"])
            acc[a].append(int(r["phr_end"]) - int(r["phr_start"]))
        PHR_LEN[g] = {a: float(np.median(v)) for a, v in acc.items()}
    else:
        PHR_LEN[g] = {a: 100000.0 for a in ALL}

WIN = {"0-100kb": (0, 100000), "100-600kb": (100000, 600000)}
NH = {}; CN = {}
for g in GEN:
    W = list(csv.DictReader(open(f"{FB}/data_fb/{g}.windows.tsv"), delimiter="\t"))
    NH[g] = collections.Counter(arm(w["end"]) for w in W)
    CN[g] = collections.defaultdict(list)
    with gzip.open(f"{FB}/data_fb/{g}.places.tsv.gz", "rt") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            da, db = int(x["distance_a"]), int(x["distance_b"])
            for wn, (lo, hi) in WIN.items():
                if lo <= da < hi and lo <= db < hi:
                    a, b = arm(x["end_a"]), arm(x["end_b"])
                    if base(a) != base(b):
                        CN[g][wn].append((min(int(x["other_a"]), int(x["other_b"])), tuple(sorted((a, b)))))


def rows_for(wn, t, extra, armkeep=None, shared_only=False, min_margin=None):
    U = sorted(set().union(*[set(NH[g]) for g in GEN]) & set(ALL) - extra)
    rows = []
    for gi, g in enumerate(GEN):
        c = collections.Counter(p for m, p in CN[g][wn] if m >= t)
        K = [a for a in U if a in NH[g] and a not in EX[g] and a in COV[g]]
        for a, b in itertools.combinations(K, 2):
            if base(a) == base(b):
                continue
            if armkeep is not None and (a not in armkeep or b not in armkeep):
                continue
            sim = S.get((a, b), 0.0)
            if shared_only and sim <= 0:
                continue
            y = c[tuple(sorted((a, b)))]
            off = math.log(NH[g][a] * NH[g][b])
            cv = ([float(a[-1] == b[-1]), abs(math.log10(clen[base(a)] / clen[base(b)])),
                   float(a in sl.ACRO_P) + float(b in sl.ACRO_P),
                   float(base(a) in sl.SEX_CHR) + float(base(b) in sl.SEX_CHR),
                   abs(math.log10(PHR_LEN[g].get(a, 100000) / PHR_LEN[g].get(b, 100000)))] +
                  [abs(vi - vj) for vi, vj in zip(COV[g][a], COV[g][b])])
            rows.append(dict(gi=gi, g=g, a=a, b=b, off=off, y=y, sim=sim, cv=cv))
    return U, rows


def design(rows, U, cov_mode="fb", arm_effects=True, class_mode="top_third",
           sim_mode=None, include_community=False, extra_class_cut=None):
    """cov_mode: 'fb' (compartment/alu/l1 diffs only, as fb_pois.py), 'full' (adds
    same-type, chrom size ratio, acro/XY count, PHR length), 'none'."""
    n = len(rows); gi = np.array([r["gi"] for r in rows]); y = np.array([r["y"] for r in rows], float)
    off = np.array([r["off"] for r in rows], float); sim = np.array([r["sim"] for r in rows], float)
    top = (sim > q3) * 1.0; mid = ((sim > q2) & (sim <= q3)) * 1.0
    blocks = [np.eye(len(GEN))[gi]]
    # covariates: fb_pois.py design uses cv[2:] (the three arm covariate differences) only
    ncov_per_g = 3 if cov_mode == "fb" else (8 if cov_mode == "full" else 0)
    if cov_mode != "none":
        C = np.zeros((n, len(GEN) * ncov_per_g))
        allcv = np.array([r["cv"] for r in rows], float)
        if cov_mode == "fb":
            use = allcv[:, 5:8]  # compartment, alu, l1 differences (fb_pois.py)
        else:
            use = allcv[:, :8]   # + same type, log size ratio, acro/XY count, |log PHR len diff|
        for g in range(len(GEN)):
            m = gi == g
            V = use.copy()
            if m.any():
                mu_ = V[m].mean(0); sd_ = V[m].std(0); sd_ = np.where(sd_ > 0, sd_, 1.0)
                V = (V - mu_) / sd_
            C[m, g * ncov_per_g:(g + 1) * ncov_per_g] = V[m, :]
        blocks.append(C)
    if arm_effects:
        Z = np.zeros((n, len(GEN) * len(U)))
        ix = {a: i for i, a in enumerate(U)}
        for k, r in enumerate(rows):
            Z[k, r["gi"] * len(U) + ix[r["a"]]] = 1
            Z[k, r["gi"] * len(U) + ix[r["b"]]] = 1
        blocks.append(Z)
    sim_info = {}
    if class_mode == "top_third":
        blocks.append(np.c_[top, mid]); sim_info = dict(top_col=-2, third_col=-1)
    elif class_mode == "top_only":
        blocks.append(top[:, None]); sim_info = dict(top_col=-1)
    elif class_mode == "binary":
        cut = q3 if extra_class_cut is None else extra_class_cut
        blocks.append((sim > cut).astype(float)[:, None]); sim_info = dict(top_col=-1)
    elif class_mode == "community":
        com = np.array([float(COMM.get(r["a"]) is not None and COMM.get(r["a"]) == COMM.get(r["b"])) for r in rows])
        blocks.append(com[:, None]); sim_info = dict(com_col=-1)
    if sim_mode is not None:
        v = sim.copy()
        if sim_mode == "std":
            v = (v - v.mean()) / (v.std() if v.std() > 0 else 1.0)
        blocks.append(v[:, None]); sim_info = dict(sim_col=-1, sim_sd=float(sim.std()), sim_mean=float(sim.mean()))
    X = np.hstack(blocks)
    return X, y, off, top, mid, sim, sim_info


def fit_glm(X, y, off, w=None, ridge=1e-3):
    return sl.glm_poisson(X, y, off=off, w=w, ridge=ridge)


def ratio_stats(b, sim_info, X, y, off, top, mid, df=None, class_mode="top_third"):
    out = {}
    if class_mode == "top_third":
        out["top_coef"] = float(np.exp(b[sim_info["top_col"]]))
        out["third_coef"] = float(np.exp(b[sim_info["third_col"]]))
    elif class_mode in ("top_only", "binary"):
        out["top_coef"] = float(np.exp(b[sim_info["top_col"]]))
    elif class_mode == "community":
        out["community_coef"] = float(np.exp(b[sim_info["com_col"]]))
    if "sim_col" in sim_info:
        out["sim_per_sd"] = float(np.exp(b[sim_info["sim_col"]]))
        if sim_info["sim_sd"] > 0:
            out["sim_per_0.1"] = float(np.exp(b[sim_info["sim_col"]] / sim_info["sim_sd"] * 0.1))
    return out


def fit_variant(rows, U, cov_mode, arm_effects, class_mode, sim_mode=None, offset="n_ends",
                low_only=False, extra_class_cut=None, include_community=False):
    X, y, off, top, mid, sim, sim_info = design(rows, U, cov_mode=cov_mode, arm_effects=arm_effects,
                                                class_mode=class_mode, sim_mode=sim_mode,
                                                extra_class_cut=extra_class_cut)
    if offset == "none":
        offv = np.zeros_like(off)
    else:
        offv = off
    if low_only:
        mask = (top + mid) == 0
        Xf = X; off_all = offv; y_all = y
        bfit = fit_glm(X[mask], y[mask], offv[mask])
        mu = np.exp(np.clip(Xf @ bfit["b"] + off_all, -30, 30)) * bfit["scale"]
        out = {}
        for lab, m in (("top", top == 1), ("third", mid == 1)):
            out[f"{lab}_ratio"] = float(y_all[m].sum() / max(mu[m].sum(), 1e-300))
        out["b"] = bfit["b"]; out["fit"] = bfit
        return out
    bfit = fit_glm(X, y, offv)
    mu = bfit["mu"]
    out = ratio_stats(bfit["b"], sim_info, X, y, offv, top, mid, class_mode=class_mode)
    out["b"] = bfit["b"]; out["fit"] = bfit; out["mu"] = mu; out["sim_info"] = sim_info
    out["X"] = X; out["off"] = offv; out["y"] = y
    return out


def arm_effect_matrix(b, U):
    nG = len(GEN); nZ = nG * len(U)
    # last block(s) after arm effects: classes/sim appended at end; arm effects are before them
    # find offset from end by trying to locate: classes count depends on call; pass explicit caller
    return b


def diagnostics(wn, t=3, extra=set()):
    U, rows = rows_for(wn, t, extra)
    # main joint model as fb_pois
    m_fb = fit_variant(rows, U, "fb", True, "top_third")
    m_full = fit_variant(rows, U, "full", True, "top_third")
    m_fb_noarm = fit_variant(rows, U, "fb", False, "top_third")
    m_full_noarm = fit_variant(rows, U, "full", False, "top_third")
    m_fb_nocov = fit_variant(rows, U, "none", True, "top_third")
    m_full_nocov = m_fb_nocov
    m_fb_neither = fit_variant(rows, U, "none", False, "top_third")
    m_fb_diss = fit_variant(rows, U, "fb", True, "top_third", low_only=True)
    m_full_diss = fit_variant(rows, U, "full", True, "top_third", low_only=True)
    m_full_cont = fit_variant(rows, U, "full", True, None, sim_mode="std")
    m_fb_cont = fit_variant(rows, U, "fb", True, None, sim_mode="std")
    m_full_cont_noarm = fit_variant(rows, U, "full", False, None, sim_mode="std")
    m_fb_cont_noarm = fit_variant(rows, U, "fb", False, None, sim_mode="std")
    # binary cuts
    m_bin75 = fit_variant(rows, U, "full", True, "binary", extra_class_cut=q3)
    m_bin90 = fit_variant(rows, U, "full", True, "binary", extra_class_cut=float(np.quantile(pos, .9)))
    m_com_full = fit_variant(rows, U, "full", True, "community")
    m_com_fb = fit_variant(rows, U, "fb", True, "community")
    # exposure none
    m_full_nooff = fit_variant(rows, U, "full", True, "top_third", offset="none")
    m_fb_nooff = fit_variant(rows, U, "fb", True, "top_third", offset="none")

    # arm effects: positions: nG intercepts + nG*ncov + nG*len(U) arm effects
    def extract_arm(b, cov_mode):
        nG = len(GEN)
        ncov = 3 if cov_mode == "fb" else (8 if cov_mode == "full" else 0)
        nZ = nG * len(U)
        return b[nG + nG * ncov:nG + nG * ncov + nZ].reshape(nG, len(U))

    aj_full = extract_arm(m_full["b"], "full")
    aj_fb = extract_arm(m_fb["b"], "fb")
    aj_nocov = extract_arm(m_fb_nocov["b"], "none")
    al_full = extract_arm(m_full_diss["b"], "full") if False else None
    # dissimilar fit b is of XL design (no classes) built by fit_variant low_only which built
    # with class_mode top_third -> includes class columns but fitted only low rows; columns same.
    al_full = extract_arm(m_full_diss["b"], "full")
    al_fb = extract_arm(m_fb_diss["b"], "fb")
    # similarity exposure per arm: sum sim and n top partners over rows (genome-averaged)
    nt = collections.Counter(); sumsim = collections.Counter()
    for r in rows:
        if r["sim"] > q3:
            nt[r["a"]] += 1; nt[r["b"]] += 1
        sumsim[r["a"]] += r["sim"]; sumsim[r["b"]] += r["sim"]
    ajm = aj_full.mean(0); alm = al_full.mean(0); afbm = aj_fb.mean(0)
    nt_arr = np.array([nt[a] for a in U], float)
    ss_arr = np.array([sumsim[a] for a in U], float)
    arm_rows = []
    for i, a in enumerate(U):
        arm_rows.append(dict(window=wn, margin=t, arm=a, effect_joint_full=float(ajm[i]),
                             effect_joint_fb=float(afbm[i]), effect_dissimilar_full=float(alm[i]),
                             effect_joint_nocov=float(aj_nocov.mean(0)[i]),
                             n_top_partners=int(nt[a]), sum_similarity=float(sumsim[a]),
                             low_exp=float(sum(r["off"] for r in rows if r["a"] == a or r["b"] == a) / 2)))
    diag = dict(
        window=wn, margin=t, n_rows=len(rows), n_contacts=float(sum(r["y"] for r in rows)),
        n_arms=len(U),
        corr_joint_dissimilar_full=float(np.corrcoef(ajm, alm)[0, 1]),
        corr_joint_dissimilar_fb=float(np.corrcoef(aj_fb.mean(0), al_fb.mean(0))[0, 1]),
        corr_joint_full_nocov=float(np.corrcoef(ajm, aj_nocov.mean(0))[0, 1]),
        sd_joint_full=float(ajm.std()), sd_joint_fb=float(afbm.std()),
        sd_dissimilar_full=float(alm.std()),
        sd_joint_nocov=float(aj_nocov.mean(0).std()),
        spearman_joint_n_top=float(spearmanr(nt_arr, ajm)[0]),
        spearman_joint_sum_sim=float(spearmanr(ss_arr, ajm)[0]),
        spearman_joint_n_top_fb=float(spearmanr(nt_arr, afbm)[0]),
        spearman_dissimilar_n_top=float(spearmanr(nt_arr, alm)[0]),
        pearson_joint_n_top=float(np.corrcoef(nt_arr, ajm)[0, 1]),
        pearson_joint_sum_sim=float(np.corrcoef(ss_arr, ajm)[0, 1]),
    )
    variants = {}
    def add(name, d, prefix=""):
        for k, v in d.items():
            if k not in ("b", "fit", "mu", "sim_info", "X", "off", "y"):
                variants[f"{prefix}{name}_{k}"] = float(v) if isinstance(v, (int, float, np.floating)) else v
    # main coefficients/ratios
    for nm, d in (("fb_joint", m_fb), ("full_joint", m_full), ("fb_noarm", m_fb_noarm),
                  ("full_noarm", m_full_noarm), ("fb_arm_nocov", m_fb_nocov),
                  ("fb_neither", m_fb_neither), ("full_dissimilar", m_full_diss),
                  ("fb_dissimilar", m_fb_diss), ("full_binary_q75", m_bin75),
                  ("full_binary_q90", m_bin90), ("full_community", m_com_full),
                  ("fb_community", m_com_fb), ("full_no_offset", m_full_nooff),
                  ("fb_no_offset", m_fb_nooff)):
        add(nm, d)
    # continuous similarity: per-SD coefficient and top vs lower at mean similarity
    for nm, d in (("full_cont_arm", m_full_cont), ("fb_cont_arm", m_fb_cont),
                  ("full_cont_noarm", m_full_cont_noarm), ("fb_cont_noarm", m_fb_cont_noarm)):
        add(nm, d)
        bsim = d["b"][d["sim_info"]["sim_col"]]
        topr = np.array([r["sim"] for r in rows if r["sim"] > q3])
        lowr = np.array([r["sim"] for r in rows if r["sim"] <= q2])
        # standardised sim: simulate difference at means using raw beta = bsim/sd
        sd = d["sim_info"]["sim_sd"]
        variants[f"{nm}_top_vs_low_at_mean"] = float(np.exp(bsim / sd * (topr.mean() - lowr.mean())))
    # crude counts per exposure unit by class (no model)
    for lab, m in (("low", (np.array([r["sim"] for r in rows]) <= q2)),
                   ("third", ((np.array([r["sim"] for r in rows]) > q2) & (np.array([r["sim"] for r in rows]) <= q3))),
                   ("top", (np.array([r["sim"] for r in rows]) > q3))):
        ey = np.array([r["y"] for r in rows])[m]; ee = np.exp(np.array([off for off in [r["off"] for r in rows]])[m])
        variants[f"crude_{lab}_per_exposure"] = float(ey.sum() / ee.sum())
    return variants, diag, pd.DataFrame(arm_rows), (U, rows, m_full, m_full_diss, m_fb, m_fb_diss)


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    # 1. reproduce and extend variants over window/margin/armset
    rows_out = []
    for wn in ("0-100kb", "100-600kb"):
        for armset, extra in (("main", set()), ("noXY", {"chrX_q", "chrY_q"})):
            for t in (1, 2, 3, 9):
                U, rows = rows_for(wn, t, extra)
                d = dict(window=wn, armset=armset, margin=t, n_rows=len(rows),
                         n_contacts=float(sum(r["y"] for r in rows)), n_arms=len(U))
                for nm, cov, arm_e, low in (
                    ("fb_joint", "fb", True, False), ("full_joint", "full", True, False),
                    ("fb_noarm", "fb", False, False), ("full_noarm", "full", False, False),
                    ("nocov_arm", "none", True, False), ("neither", "none", False, False),
                    ("fb_dissimilar", "fb", True, True), ("full_dissimilar", "full", True, True)):
                    r = fit_variant(rows, U, cov, arm_e, "top_third", low_only=low)
                    for k, v in r.items():
                        if k in ("b", "fit", "mu", "sim_info", "X", "off", "y"):
                            continue
                        d[f"{nm}_{k}"] = float(v)
                for nm, cov, arm_e in (("full_cont_arm", "full", True), ("fb_cont_arm", "fb", True),
                                       ("full_cont_noarm", "full", False), ("nocov_cont_arm", "none", True)):
                    r = fit_variant(rows, U, cov, arm_e, None, sim_mode="std")
                    d[f"{nm}_per_sd"] = r["sim_per_sd"]
                    d[f"{nm}_per_0.1"] = r["sim_per_0.1"]
                    simv = np.array([r0["sim"] for r0 in rows])
                    topr = simv[simv > q3].mean(); lowr = simv[simv <= q2].mean()
                    d[f"{nm}_top_vs_low_at_mean"] = float(np.exp(np.log(r["sim_per_sd"]) * (topr - lowr) / (simv.std() / (simv.std() if simv.std() > 0 else 1))))
                    # note: sim_per_sd is exp(beta per 1 SD), so top-vs-low at mean difference:
                    d[f"{nm}_top_vs_low_at_mean"] = float(np.exp(np.log(r["sim_per_sd"]) / simv.std() * (topr - lowr)))
                rows_out.append(d)
                print("variant", wn, armset, t, "fb_joint", round(d.get("fb_joint_top_coef", np.nan), 4),
                      "full_joint", round(d.get("full_joint_top_coef", np.nan), 4), flush=True)
    pd.DataFrame(rows_out).to_csv(f"{OUTDIR}/six_poisson_variants.tsv", sep="\t", index=False)

    # 2. diagnostics at margin 3 main, both windows
    all_diag = []
    armdfs = []
    for wn in ("0-100kb", "100-600kb"):
        variants, diag, armdf, state = diagnostics(wn, 3, set())
        diag.update({f"var_{k}": v for k, v in variants.items()})
        all_diag.append(diag)
        armdfs.append(armdf)
        print("diag", wn, {k: round(v, 4) if isinstance(v, float) else v for k, v in diag.items()
                           if k.startswith(("corr", "spearman", "pearson", "sd"))}, flush=True)
    pd.DataFrame(all_diag).to_csv(f"{OUTDIR}/six_poisson_diagnostics.tsv", sep="\t", index=False)
    pd.concat(armdfs).to_csv(f"{OUTDIR}/six_poisson_arm_effects.tsv", sep="\t", index=False)

    # 3. leave-one-arm-out and leave-one-community-out on full joint model, margin 3 main
    loo_rows = []
    for wn in ("0-100kb", "100-600kb"):
        U, rows = rows_for(wn, 3, set())
        full = fit_variant(rows, U, "full", True, "top_third")
        full_fb = fit_variant(rows, U, "fb", True, "top_third")
        base_full = full["top_coef"]; base_fb = full_fb["top_coef"]
        for a in U:
            keep = set(U) - {a}
            rr = [r for r in rows if r["a"] in keep and r["b"] in keep]
            if len(rr) < 20:
                continue
            m1 = fit_variant(rr, [x for x in U if x != a], "full", True, "top_third")
            m2 = fit_variant(rr, [x for x in U if x != a], "fb", True, "top_third")
            loo_rows.append(dict(window=wn, kind="leave_one_arm", name=a, ratio_full=m1["top_coef"],
                                 ratio_fb=m2["top_coef"], base_full=base_full, base_fb=base_fb,
                                 delta_full=m1["top_coef"] - base_full, delta_fb=m2["top_coef"] - base_fb,
                                 n_rows=len(rr)))
        # leave one community
        for cm in sorted({COMM.get(a) for a in U}):
            keep = {a for a in U if COMM.get(a) != cm}
            rr = [r for r in rows if r["a"] in keep and r["b"] in keep]
            if len(rr) < 20:
                continue
            m1 = fit_variant(rr, [x for x in U if x in keep], "full", True, "top_third")
            m2 = fit_variant(rr, [x for x in U if x in keep], "fb", True, "top_third")
            loo_rows.append(dict(window=wn, kind="leave_one_community", name=cm, ratio_full=m1["top_coef"],
                                 ratio_fb=m2["top_coef"], base_full=base_full, base_fb=base_fb,
                                 delta_full=m1["top_coef"] - base_full, delta_fb=m2["top_coef"] - base_fb,
                                 n_rows=len(rr)))
        print("loo", wn, "done", flush=True)
    pd.DataFrame(loo_rows).to_csv(f"{OUTDIR}/six_poisson_loo.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
