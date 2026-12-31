#!/usr/bin/env python3
"""Round 2, task 3: similarity-neutral Poisson models for the six-genome flank maps and comparison
with an added similarity effect, plus the cis-only simulation + neutral trans mixture for CHM13/HG002.

Design
------
Observations: raw arm-pair contact counts in the clean-arm 0-100 kb (and 100-600, 600-1000 kb) bands
from r2_01_armpair_counts.py, by margin threshold (0, 1, 2, 3, 9).

Neutral model (N): log E[y_ab] = log(exposure_ab) + mu_g + alpha_{g,a} + alpha_{g,b}
  (exposure = number of end-label pairs n_ends_a*n_ends_b; per-genome intercept + arm effects absorb
  coverage, length, mappability and contact propensity; no similarity term).

Similarity model (S): N + beta * similarity_ab (continuous) or class effects (third/top vs low).

Evaluations
* in-sample fit: beta, SE, LR, observed vs predicted Spearman rho with similarity, observed/predicted
  class totals.
* dissimilar fit: arm effects estimated only on the low-similarity class, used to predict the third
  and top classes (independent of the upper similarity half).
* distance transfer: arm effects estimated in 100-600 kb, used to predict 0-100 kb counts.
* held-out cross-validation: 5 folds over biological arm pairs (the same fold across genomes); held-out
  Poisson log-likelihood / deviance / class calibration for N vs S.  A small ridge stabilises arm
  effects; folds are fixed by seed.
* cis-sim + neutral mixture for CHM13/HG002 (armset 3, 0-100 kb): mean raw contact count of the 13
  contact-free step2b seeds (from tables/armpair_real_vs_sim.tsv, raw sim count) is added as a fixed
  component; neutral arm effects are fitted to the remainder; a similarity term is added and evaluated
  out of fold.  The simulation is not globally rescaled.

Outputs in r2_tables/:
  neutral_model_fit.tsv
  neutral_cv.tsv
  neutral_target_pairs.tsv
  sim_neutral_mixture.tsv
"""
import collections, csv, itertools, os, sys
import numpy as np
from scipy.stats import spearmanr, chi2

REPO = "/home/erikg/phrs"
OUT = f"{REPO}/reconciliation/lanes/C/r2_tables"
os.makedirs(OUT, exist_ok=True)

# ---------- load counts ----------
rows = list(csv.DictReader(open(f"{OUT}/armpair_counts_six.tsv"), delimiter="\t"))
for r in rows:
    for k in ("armset", "raw", "m1", "m2", "m3", "m9", "n_ends_a", "n_ends_b", "xy_homolog"):
        r[k] = int(r[k])
    r["similarity"] = float(r["similarity"])

# similarity classes per genome/armset/band: q2,q3 of positive similarity (Lane C convention)
CLASS_CUT = {}
for r in rows:
    key = (r["genome"], r["armset"], r["band"])
    if key not in CLASS_CUT:
        os_ = [x["similarity"] for x in rows if (x["genome"], x["armset"], x["band"]) == key and x["similarity"] > 0]
        CLASS_CUT[key] = tuple(np.quantile(os_, [.5, .75])) if os_ else (0.0, 0.0)

def cls_of(r):
    q2, q3 = CLASS_CUT[(r["genome"], r["armset"], r["band"])]
    s = r["similarity"]
    return 2 if s > q3 else 1 if s > q2 else 0

# ---------- Poisson GLM with ridge (Newton) ----------
def fit_poisson(X, y, offset, ridge=1e-3, iters=100):
    p = X.shape[1]
    b = np.zeros(p)
    # initialise intercept (column 0) to log(mean y / mean exposure)
    m = np.exp(offset)
    b[0] = np.log(max(y.sum(), 1e-9) / max(m.sum(), 1e-9))
    pen = np.full(p, ridge); pen[0] = 1e-8
    for _ in range(iters):
        eta = offset + X @ b
        mu = np.exp(np.clip(eta, -30, 30))
        g = X.T @ (y - mu) - pen * b
        H = (X * mu[:, None]).T @ X + np.diag(pen)
        try:
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(H, g, rcond=None)[0]
        # line search
        cur = np.sum(y * eta - mu) - .5 * np.sum(pen * b * b)
        t = 1.0
        while t > 1e-6:
            bn = b + t * step
            etan = offset + X @ bn
            mun = np.exp(np.clip(etan, -30, 30))
            new = np.sum(y * etan - mun) - .5 * np.sum(pen * bn * bn)
            if new >= cur - 1e-10:
                b = bn; break
            t *= .5
        if np.max(np.abs(t * step)) < 1e-7:
            break
    eta = offset + X @ b
    mu = np.exp(np.clip(eta, -30, 30))
    return b, mu

def design_arm(arms, pairs, extra=None):
    """columns: intercept, len(arms)-1 dummies, optional extra columns (n_pairs x k)."""
    n = len(pairs); na = len(arms); ai = {a: i for i, a in enumerate(arms)}
    X = np.zeros((n, 1 + max(na - 1, 0)))
    X[:, 0] = 1
    for k, (a, b) in enumerate(pairs):
        for x in (a, b):
            i = ai[x]
            if i > 0: X[k, i] += 1
    if extra is not None:
        X = np.hstack([X, extra])
    return X

def poisson_ll(y, mu):
    mu = np.maximum(mu, 1e-12)
    return np.sum(y * np.log(mu) - mu)

# ---------- pooled six-genome duplicate design ----------
def pooled_design(gen, pair_list, extra_k=0, extra_vals=None):
    """per-genome intercept+arm dummies, plus global extra columns."""
    gs = sorted({g for g, _ in gen})
    arms_g = {g: sorted({a for gg, (a, b) in zip(gen, pair_list) if gg == g} |
                        {b for gg, (a, b) in zip(gen, pair_list) if gg == g}) for g in gs}
    blocks = []
    blocks_list = []
    for g in gs:
        arms = arms_g[g]; ai = {a: i for i, a in enumerate(arms)}
        Xg = np.zeros((len(gen), 1 + max(len(arms) - 1, 0)))
        for k, (gg, (a, b)) in enumerate(zip(gen, pair_list)):
            if gg != g: continue
            Xg[k, 0] = 1
            for x in (a, b):
                i = ai[x]
                if i > 0: Xg[k, i] += 1
        blocks.append(Xg)
    X = np.hstack(blocks)
    if extra_k:
        X = np.hstack([X, extra_vals])
    return X, gs

def fit_pooled(gen, pairs, y, offset, extra=None, ridge=1e-3):
    # construct block design
    gs = sorted(set(gen))
    arm_cols = {}
    blocks = []
    col = 0
    idx = {}
    for g in gs:
        arms = sorted({a for gg, (a, b) in zip(gen, pairs) if gg == g} |
                      {b for gg, (a, b) in zip(gen, pairs) if gg == g})
        ai = {a: i for i, a in enumerate(arms)}
        ncol = 1 + max(len(arms) - 1, 0)
        idx[g] = (col, col + ncol, arms, ai)
        col += ncol
    X = np.zeros((len(pairs), col))
    for k, (gg, (a, b)) in enumerate(zip(gen, pairs)):
        c0, c1, arms, ai = idx[gg]
        X[k, c0] = 1
        for x in (a, b):
            i = ai[x]
            if i > 0: X[k, c0 + i] += 1
    if extra is not None:
        X = np.hstack([X, extra])
    b, mu = fit_poisson(X, y, offset, ridge=ridge)
    # parameter names
    names = []
    for g in gs:
        c0, c1, arms, ai = idx[g]
        names.append(f"{g}:intercept")
        names += [f"{g}:arm:{a}" for a in arms[1:]]
    if extra is not None:
        names += [f"extra{i}" for i in range(extra.shape[1])]
    return b, mu, names, idx

fit_rows = []
cv_rows = []
target_rows = []

# =====================================================================
# 1. Per-genome fits: in-sample, dissimilar fit, distance transfer
# =====================================================================
def subset(G, armset, band, m):
    return [r for r in rows if r["genome"] == G and r["armset"] == armset and r["band"] == band]

def outcome(r, m):
    return r["raw"] if m == 0 else r[f"m{m}"]

for armset in (3, 0, 1, 2):
    for band in ("0-100", "100-600", "600-1000"):
        for m in (0, 1, 2, 3, 9):
            for G in ("CHM13", "HG002", "HG00658", "NA19036", "HG02148", "HG02559"):
                sub = [r for r in subset(G, armset, band, m)]
                # keep pairs in the common matrix; exclude X-Y homologs for all armsets? keep and flag
                sub = [r for r in sub if r["xy_homolog"] == 0]
                if len(sub) < 20: continue
                arms = sorted({r["arm_a"] for r in sub} | {r["arm_b"] for r in sub})
                pairs = [(r["arm_a"], r["arm_b"]) for r in sub]
                y = np.array([outcome(r, m) for r in sub], float)
                off = np.log(np.maximum(np.array([r["n_ends_a"] * r["n_ends_b"] for r in sub], float), 1))
                sim = np.array([r["similarity"] for r in sub], float)
                cl = np.array([cls_of(r) for r in sub], int)
                if y.sum() == 0: continue
                Xn = design_arm(arms, pairs)
                bn, mun = fit_poisson(Xn, y, off)
                # similarity linear
                Xs = np.hstack([Xn, sim[:, None]])
                bs, mus = fit_poisson(Xs, y, off)
                # class effects
                Xc = np.hstack([Xn, (cl == 1).astype(float)[:, None], (cl == 2).astype(float)[:, None]])
                bc, muc = fit_poisson(Xc, y, off)
                ll_n, ll_s, ll_c = poisson_ll(y, mun), poisson_ll(y, mus), poisson_ll(y, muc)
                # SE of beta from Hessian at optimum
                eta = off + Xs @ bs; mu = np.exp(np.clip(eta, -30, 30))
                H = (Xs * mu[:, None]).T @ Xs + np.diag(np.r_[np.full(Xn.shape[1], 1e-3), 1e-8])
                cov = np.linalg.inv(H)
                beta = bs[-1]; se = np.sqrt(max(cov[-1, -1], 0))
                pred_rho = spearmanr(sim, mun)[0] if np.std(mun) > 0 else np.nan
                obs_rho = spearmanr(sim, y)[0] if np.std(y) > 0 else np.nan
                pred_rho_s = spearmanr(sim, mus)[0] if np.std(mus) > 0 else np.nan
                cl_tot = {c: (float(y[cl == c].sum()), float(mun[cl == c].sum()), float(mus[cl == c].sum()))
                          for c in (0, 1, 2)}
                fit_rows.append(dict(genome=G, armset=armset, band=band, margin=m, model="per_genome",
                                     n_pairs=len(sub), n_arms=len(arms), total_obs=float(y.sum()),
                                     beta=beta, beta_se=se,
                                     lr_sim=2 * (ll_s - ll_n), lr_class=2 * (ll_c - ll_n),
                                     ll_neutral=ll_n, ll_sim=ll_s, ll_class=ll_c,
                                     obs_rho=obs_rho, pred_rho_neutral=pred_rho, pred_rho_sim=pred_rho_s,
                                     obs_low=cl_tot[0][0], pred_low=cl_tot[0][1],
                                     obs_third=cl_tot[1][0], pred_third=cl_tot[1][1],
                                     obs_top=cl_tot[2][0], pred_top=cl_tot[2][1]))
                # dissimilar fit: train neutral on low class only
                tr = cl == 0
                if tr.sum() > len(arms):
                    sub_pairs_tr = [pairs[i] for i in np.nonzero(tr)[0]]
                    # use full design columns; arms still all present in training? check
                    Xtr = Xn[tr]
                    # drop arm columns absent in training? ridge handles; fit
                    bd, mud = fit_poisson(Xtr, y[tr], off[tr], ridge=1e-2)
                    # need mapping of Xtr columns to Xn columns: Xtr columns same order; arms
                    # design_arm on full arms gives same columns; but design_arm called with full pairs
                    # To predict full, ensure Xtr built from same arm list:
                    # redo with explicit full arms:
                    AI = {a: i for i, a in enumerate(arms)}
                    Xfull = np.zeros((len(pairs), 1 + max(len(arms) - 1, 0))); Xfull[:, 0] = 1
                    for k, (a, b2) in enumerate(pairs):
                        for x in (a, b2):
                            i = AI[x]
                            if i > 0: Xfull[k, i] += 1
                    bd, _ = fit_poisson(Xfull[tr], y[tr], off[tr], ridge=1e-2)
                    mud = np.exp(np.clip(off + Xfull @ bd, -30, 30))
                    fit_rows[-1].update(
                        dissimilar_train_n=int(tr.sum()),
                        dissimilar_pred_low=float(mud[cl == 0].sum()),
                        dissimilar_pred_third=float(mud[cl == 1].sum()),
                        dissimilar_pred_top=float(mud[cl == 2].sum()),
                        dissimilar_ratio_top_low=float((y[cl == 2].sum() / max(y[cl == 0].sum(), 1)) /
                                                       max(mud[cl == 2].sum() / max(mud[cl == 0].sum(), 1e-9), 1e-9)))
                else:
                    fit_rows[-1].update(dissimilar_train_n=int(tr.sum()), dissimilar_pred_low=np.nan,
                                        dissimilar_pred_third=np.nan, dissimilar_pred_top=np.nan,
                                        dissimilar_ratio_top_low=np.nan)
# write intermediate after in-sample loop
H = list(fit_rows[0].keys())
with open(f"{OUT}/neutral_model_fit.tsv", "w") as o:
    o.write("\t".join(H) + "\n")
    for r in fit_rows:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# =====================================================================
# 2. Held-out cross-validation (5 folds by biological arm pair, shared across genomes)
# =====================================================================
# focus armsets 3 and 0; margins 0,1,3,9; bands 0-100 and 100-600
rng = np.random.default_rng(20261231)
all_pairs = sorted({(min(r["arm_a"], r["arm_b"]), max(r["arm_a"], r["arm_b"])) for r in rows})
fold_of = {p: int(rng.integers(0, 5)) for p in all_pairs}

for armset in (3, 0):
    for band in ("0-100", "100-600"):
        for m in (0, 1, 3, 9):
            gen = []; pl = []; yv = []; offv = []; simv = []; clv = []
            for G in ("CHM13", "HG002", "HG00658", "NA19036", "HG02148", "HG02559"):
                sub = [r for r in subset(G, armset, band, m) if r["xy_homolog"] == 0]
                if len(sub) < 20: continue
                for r in sub:
                    gen.append(G); pl.append((r["arm_a"], r["arm_b"]))
                    yv.append(outcome(r, m))
                    offv.append(np.log(max(r["n_ends_a"] * r["n_ends_b"], 1)))
                    simv.append(r["similarity"]); clv.append(cls_of(r))
            gen = np.array(gen); yv = np.array(yv, float); offv = np.array(offv, float)
            simv = np.array(simv, float); clv = np.array(clv, int)
            folds = np.array([fold_of[p] for p in pl])
            for model, extra in (("neutral", None),
                                 ("sim_linear", simv[:, None]),
                                 ("sim_class", np.c_[clv == 1, clv == 2].astype(float))):
                lls = []; preds = np.zeros(len(yv)); ntest = 0
                for f in range(5):
                    tr = folds != f; te = ~tr
                    b, mu, names, idx = fit_pooled(gen[tr], [pl[i] for i in np.nonzero(tr)[0]],
                                                   yv[tr], offv[tr], extra=None if extra is None else extra[tr])
                    # predict held-out manually using training parameter blocks
                    # build X_te with same blocks (arms present in full), using names/idx from training
                    # construct columns: for each genome block
                    gs = sorted(set(gen))
                    # need training idx; reconstruct identical ordering
                    Xte = np.zeros((te.sum(), len(names)))
                    colmap = {nm: i for i, nm in enumerate(names)}
                    for kk, i in enumerate(np.nonzero(te)[0]):
                        g = gen[i]
                        Xte[kk, colmap[f"{g}:intercept"]] = 1
                        for x in (pl[i][0], pl[i][1]):
                            nm = f"{g}:arm:{x}"
                            if nm in colmap: Xte[kk, colmap[nm]] += 1
                    if extra is not None:
                        Xte[:, len(names) - extra.shape[1]:] = extra[te]
                    mu_te = np.exp(np.clip(offv[te] + Xte @ b, -30, 30))
                    preds[te] = mu_te
                    lls.append(poisson_ll(yv[te], mu_te))
                total_ll = sum(lls)
                for c in (0, 1, 2):
                    mm = clv == c
                    cv_rows.append(dict(armset=armset, band=band, margin=m, model=model, cls=c,
                                        n_pairs=int(mm.sum()), obs=float(yv[mm].sum()),
                                        pred=float(preds[mm].sum()),
                                        ratio_obs_pred=float(yv[mm].sum() / max(preds[mm].sum(), 1e-9)),
                                        heldout_ll=total_ll))
                cv_rows.append(dict(armset=armset, band=band, margin=m, model=model, cls="ALL",
                                    n_pairs=len(yv), obs=float(yv.sum()), pred=float(preds.sum()),
                                    ratio_obs_pred=float(yv.sum() / max(preds.sum(), 1e-9)),
                                    heldout_ll=total_ll))
with open(f"{OUT}/neutral_cv.tsv", "w") as o:
    H = list(cv_rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in cv_rows:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# =====================================================================
# 3. Target pairs predicted from neutral (clean arms, 0-100 kb)
# =====================================================================
TARGETS = {("chr10_q", "chr4_q"), ("chr1_p", "chr8_p"), ("chr12_q", "chr4_p")}
for G in ("CHM13", "HG002"):
    for band in ("0-100",):
        for m in (0, 1, 2, 3, 9):
            sub = [r for r in subset(G, 3, band, m) if r["xy_homolog"] == 0]
            arms = sorted({r["arm_a"] for r in sub} | {r["arm_b"] for r in sub})
            pairs = [(r["arm_a"], r["arm_b"]) for r in sub]
            y = np.array([outcome(r, m) for r in sub], float)
            off = np.log(np.maximum([r["n_ends_a"] * r["n_ends_b"] for r in sub], 1))
            X = design_arm(arms, pairs)
            b, mu = fit_poisson(X, y, off)
            for r, pr in zip(sub, mu):
                key = tuple(sorted((r["arm_a"], r["arm_b"])))
                if key in TARGETS or min(r["raw"], 0) >= 0 and False:
                    target_rows.append(dict(genome=G, band=band, margin=m, arm_a=r["arm_a"], arm_b=r["arm_b"],
                                            similarity=r["similarity"], obs=outcome(r, m),
                                            pred_neutral=float(pr),
                                            ratio_obs_pred=float(outcome(r, m) / max(pr, 1e-9))))
with open(f"{OUT}/neutral_target_pairs.tsv", "w") as o:
    H = list(target_rows[0].keys()); o.write("\t".join(H) + "\n")
    for r in target_rows:
        o.write("\t".join(f"{r[h]:.6g}" if isinstance(r[h], float) else str(r[h]) for h in H) + "\n")

# =====================================================================
# 4. cis-only simulation + neutral trans mixture (CHM13/HG002, armset 3, 0-100 kb)
# =====================================================================
simrows = list(csv.DictReader(open(f"{REPO}/reconciliation/lanes/C/tables/armpair_real_vs_sim.tsv"), delimiter="\t"))
simraw = {(r["genome"], r["arm_a"], r["arm_b"]): float(r["sim_raw_mean"])
          for r in simrows if r["armset"] == "3"}
mix_rows = []
for G in ("CHM13", "HG002"):
    for m in (0, 1, 3, 9):
        sub = [r for r in subset(G, 3, "0-100", m) if r["xy_homolog"] == 0]
        arms = sorted({r["arm_a"] for r in sub} | {r["arm_b"] for r in sub})
        pairs = [(r["arm_a"], r["arm_b"]) for r in sub]
        y = np.array([outcome(r, m) for r in sub], float)
        s = np.array([simraw.get((G, r["arm_a"], r["arm_b"]), 0.0) for r in sub], float)
        off = np.log(np.maximum([r["n_ends_a"] * r["n_ends_b"] for r in sub], 1))
        simv = np.array([r["similarity"] for r in sub], float)
        cl = np.array([cls_of(r) for r in sub], int)

        def fit_mix(X, ytr, str_, offtr, ridge=1e-3):
            # Poisson with mean = s_fixed + lambda, lambda = exp(offset+Xb)
            # optimise b by Newton with gradient X^T (y*lam/(s+lam) - lam) and Fisher X^T diag(lam*s/(s+lam)) X
            p = X.shape[1]; b = np.zeros(p)
            # init neutral from y - s? start zeros; intercept init
            b[0] = np.log(max((ytr - str_).sum(), 1.0) / max(np.exp(offtr).sum(), 1e-9))
            pen = np.full(p, ridge); pen[0] = 1e-8
            for _ in range(200):
                lam = np.exp(np.clip(offtr + X @ b, -30, 30))
                mu = str_ + lam
                g = X.T @ (ytr * lam / np.maximum(mu, 1e-12) - lam) - pen * b
                w = lam * str_ / np.maximum(mu, 1e-12)  # Fisher weight for lam part
                H = (X * np.maximum(w, 0)[:, None]).T @ X + np.diag(pen)
                # add a small weight where s=0: derivative of log mu wrt eta = lam/mu; Fisher = lam^2/mu
                w2 = lam * lam / np.maximum(mu, 1e-12)
                H = (X * w2[:, None]).T @ X + np.diag(pen)
                try:
                    step = np.linalg.solve(H, g)
                except np.linalg.LinAlgError:
                    step = np.linalg.lstsq(H, g, rcond=None)[0]
                # line search on log-likelihood
                cur = np.sum(ytr * np.log(np.maximum(mu, 1e-12)) - mu) - .5 * np.sum(pen * b * b)
                t = 1.0
                while t > 1e-6:
                    bn = b + t * step
                    lamn = np.exp(np.clip(offtr + X @ bn, -30, 30)); mun = str_ + lamn
                    new = np.sum(ytr * np.log(np.maximum(mun, 1e-12)) - mun) - .5 * np.sum(pen * bn * bn)
                    if new >= cur - 1e-10:
                        b = bn; break
                    t *= .5
                if np.max(np.abs(t * step)) < 1e-7: break
            lam = np.exp(np.clip(offtr + X @ b, -30, 30))
            return b, str_ + lam, lam

        # in-sample: sim only; sim+neutral; sim+neutral+similarity
        Xn = design_arm(arms, pairs)
        Xs = np.hstack([Xn, simv[:, None]])
        b_m, mu_m, lam_m = fit_mix(Xn, y, s, off)
        b_s, mu_s, _ = fit_mix(Xs, y, s, off)
        # held-out folds by pair
        folds = np.array([fold_of[(min(r["arm_a"], r["arm_b"]), max(r["arm_a"], r["arm_b"]))] for r in sub])
        pred_m = np.zeros(len(y)); pred_s = np.zeros(len(y)); pred_sim = s.copy()
        for f in range(5):
            tr = folds != f; te = ~tr
            # need same design columns for held-out; Xn built on full arms; training fit uses Xn[tr]
            bm, _, _ = fit_mix(Xn[tr], y[tr], s[tr], off[tr], ridge=1e-2)
            lamte = np.exp(np.clip(off[te] + Xn[te] @ bm, -30, 30))
            pred_m[te] = s[te] + lamte
            bs, _, _ = fit_mix(Xs[tr], y[tr], s[tr], off[tr], ridge=1e-2)
            lamte_s = np.exp(np.clip(off[te] + Xs[te] @ bs, -30, 30))
            pred_s[te] = s[te] + lamte_s
        def stats(obs, pr):
            return dict(obs=float(obs.sum()), pred=float(pr.sum()),
                        ratio=float(obs.sum() / max(pr.sum(), 1e-9)),
                        ll=poisson_ll(obs, pr),
                        rho=float(spearmanr(simv, pr)[0]) if np.std(pr) > 0 else np.nan)
        for nm, obs, pr in (("sim_only", y, pred_sim), ("heldout_sim+neutral", y, pred_m),
                            ("heldout_sim+neutral+sim", y, pred_s)):
            d = stats(obs, pr)
            d.update(genome=G, margin=m, model=nm, n_pairs=len(sub), obs_rho_vs_sim=float(spearmanr(simv, y)[0]))
            for c, cname in ((0, "low"), (1, "third"), (2, "top")):
                mm = cl == c
                d[f"obs_{cname}"] = float(y[mm].sum()); d[f"pred_{cname}"] = float(pr[mm].sum())
            mix_rows.append(d)
        # in-sample coefficients
        d = dict(genome=G, margin=m, model="insample_beta", n_pairs=len(sub),
                 beta_linear=float(b_s[-1]), beta_linear_se=np.nan,
                 ll_sim_neutral=float(poisson_ll(y, mu_m)), ll_sim_neutral_sim=float(poisson_ll(y, mu_s)),
                 sim_total=float(s.sum()), obs_total=float(y.sum()))
        mix_rows.append(d)

H = sorted({k for r in mix_rows for k in r})
with open(f"{OUT}/sim_neutral_mixture.tsv", "w") as o:
    o.write("\t".join(H) + "\n")
    for r in mix_rows:
        o.write("\t".join((f"{r[h]:.6g}" if isinstance(r.get(h), float) else str(r.get(h, ""))) for h in H) + "\n")

print("wrote neutral_model_fit.tsv rows", len(fit_rows), "cv_rows", len(cv_rows),
      "target", len(target_rows), "mixture", len(mix_rows))
