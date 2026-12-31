#!/usr/bin/env python3
"""Lane D round 2: distance interaction on A's common six-genome arm-pair rows.

Builds the same clean-arm, margin>=3 rows as Lane A / six_genome_poisson for three
mate-distance windows (0-100, 100-600, 600-1000 kb) from
`realdist/neighbours/{G}.places.tsv.gz` and fixed final33 similarity, includes zeros
for every eligible arm pair in each genome/window, and fits the Poisson count model
(per-genome intercepts and arm effects, full covariates, top/third similarity
classes).  The distance interaction is the contrast of log top-class ratios between
windows, with arm and chromosome-block bootstrap intervals (same resample across
windows).
Outputs:
  tables/r2_a_common_rows.tsv      long rows (genome x window x arm pair, zeros included)
  tables/r2_a_rows_summary.tsv     per genome/window counts, direction, MAPQ, retention
  tables/r2_distance_interaction.tsv
"""
import collections, csv, gzip, itertools, math, os, re, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats_lib as sl
import six_genome_poisson as sg

ROOT = "/home/erikg/phrs"
MOO = "/moosefs/guarracino/HPRCv2/PHR_III"
NB = f"{MOO}/simhic_final33/realdist/neighbours"
OUT = f"{ROOT}/reconciliation/lanes/D/tables"
SEED = 20261250
WINS = (("0-100kb", 0, 100000), ("100-600kb", 100000, 600000), ("600-1000kb", 600000, 1000000))


def base_chrom(e):
    m = re.match(r"chr[0-9XYM]+", e)
    return m[0] if m else "unplaced"


def arm_of_end(e):
    return base_chrom(e) + e[-2:]


def load_places_counts():
    """Per genome/window/arm-pair counts and direction/MAPQ summaries (margin>=3)."""
    nh = {}
    for g in sg.GEN:
        W = list(csv.DictReader(open(f"{NB}/{g}.windows.tsv"), delimiter="\t"))
        cnt = collections.Counter()
        for w in W:
            cnt[sg.arm(w["end"])] += 1
        nh[g] = cnt
    # counts[(g, wn)][pair] = [n_m3, n_same, n_mapq1, n_mapq2, n_m0]
    out = {}
    for g in sg.GEN:
        per = {wn: collections.defaultdict(lambda: [0, 0, 0, 0, 0]) for wn, _, _ in WINS}
        with gzip.open(f"{NB}/{g}.places.tsv.gz", "rt") as f:
            for x in csv.DictReader(f, delimiter="\t"):
                ea, eb = x["end_a"], x["end_b"]
                a, b = arm_of_end(ea), arm_of_end(eb)
                if sl.chrom_of(a) == sl.chrom_of(b):
                    continue
                da, db = int(x["distance_a"]), int(x["distance_b"])
                mo = min(int(x["other_a"]), int(x["other_b"]))
                mq = int(x["mapq"]); sd = int(x["same_direction"])
                pair = tuple(sorted((a, b)))
                for wn, lo, hi in WINS:
                    if lo <= da < hi and lo <= db < hi:
                        rec = per[wn][pair]
                        rec[4] += 1  # margin 0
                        if mo >= 3:
                            rec[0] += 1
                            rec[1] += sd
                            if mq >= 1: rec[2] += 1
                            if mq >= 2: rec[3] += 1
        out[g] = per
    return nh, out


def build_rows():
    nh, counts = load_places_counts()
    U = sorted(set().union(*[set(nh[g]) for g in sg.GEN]) & set(sg.ALL))
    # K_g exactly as in six_genome_poisson.rows_for
    Kg = {}
    for g in sg.GEN:
        Kg[g] = [a for a in U if a in nh[g] and a not in sg.EX[g] and a in sg.COV[g]]
    Ue = sorted(set().union(*[set(v) for v in Kg.values()]))
    rows = []
    for gi, g in enumerate(sg.GEN):
        K = Kg[g]
        for a, b in itertools.combinations(K, 2):
            if sg.base(a) == sg.base(b):
                continue
            sim = sg.S.get((a, b), 0.0)
            off = math.log(nh[g][a] * nh[g][b])
            cv = ([float(a[-1] == b[-1]),
                   abs(math.log10(sg.clen[sg.base(a)] / sg.clen[sg.base(b)])),
                   float(a in sl.ACRO_P) + float(b in sl.ACRO_P),
                   float(sg.base(a) in sl.SEX_CHR) + float(sg.base(b) in sl.SEX_CHR),
                   abs(math.log10(sg.PHR_LEN[g].get(a, 100000) / sg.PHR_LEN[g].get(b, 100000)))] +
                  [abs(vi - vj) for vi, vj in zip(sg.COV[g][a], sg.COV[g][b])])
            for wn, lo, hi in WINS:
                c = counts[g][wn].get(tuple(sorted((a, b))), [0, 0, 0, 0, 0])
                rows.append(dict(gi=gi, genome=g, window=wn, a=a, b=b,
                                 y=c[0], n_m3_same_direction=c[1], n_m3_mapq_ge1=c[2],
                                 n_m3_mapq_ge2=c[3], n_contacts_all=c[4], off=off, sim=sim,
                                 same_type=cv[0], abs_log_chrom_size=cv[1],
                                 acro_count=cv[2], sex_count=cv[3],
                                 abs_log_phr_len=cv[4], abs_compartment=cv[5],
                                 abs_alu=cv[6], abs_l1=cv[7]))
    return Ue, pd.DataFrame(rows), nh, counts


def rows_for_window(df, wn):
    sub = df[df.window == wn].reset_index(drop=True)
    return [r for r in sub.to_dict("records")]


def fit_model(rows, arms, arm_effects=True, low_only=False, w=None):
    # replicate sg.design's covariate scaling for these rows (design expects dicts with cv key)
    rr = []
    for r in rows:
        d = dict(r)
        d["cv"] = [r["same_type"], r["abs_log_chrom_size"], r["acro_count"], r["sex_count"],
                   r["abs_log_phr_len"], r["abs_compartment"], r["abs_alu"], r["abs_l1"]]
        rr.append(d)
    X, y, off, top, mid, sim, info = sg.design(rr, arms, cov_mode="full", arm_effects=arm_effects,
                                               class_mode="top_third")
    if low_only:
        mask = (top + mid) == 0
        ww = None if w is None else w[mask]
        bf = sl.glm_poisson(X[mask], y[mask], off=off[mask], w=ww, ridge=1e-3)
        mu = np.exp(np.clip(X @ bf["b"] + off, -30, 30)) * bf["scale"]
        wt = np.ones(len(rr)) if w is None else w
        return {"top_ratio": float((wt[top == 1] * y[top == 1]).sum() /
                                   max((wt[top == 1] * mu[top == 1]).sum(), 1e-300)),
                "third_ratio": float((wt[mid == 1] * y[mid == 1]).sum() /
                                     max((wt[mid == 1] * mu[mid == 1]).sum(), 1e-300))}
    bf = sl.glm_poisson(X, y, off=off, w=w, ridge=1e-3)
    return {"top_coef": float(np.exp(bf["b"][info["top_col"]])),
            "third_coef": float(np.exp(bf["b"][info["third_col"]])),
            "converged": int(bf["converged"]), "n_iter": bf["n_iter"]}


def main():
    U, df, nh, counts = build_rows()
    df.to_csv(f"{OUT}/r2_a_common_rows.tsv", sep="\t", index=False)
    # summary per genome/window
    srows = []
    for (g, wn), sub in df.groupby(["genome", "window"]):
        # per genome Mantel rho on nonzero-included rows (unweighted raw counts)
        rho = float(spearmanr(sub.sim, sub.y)[0]) if sub.y.std() > 0 else np.nan
        srows.append(dict(genome=g, window=wn, n_pairs=len(sub), n_contacts=int(sub.y.sum()),
                          n_nonzero_pairs=int((sub.y > 0).sum()),
                          n_m3_same_direction=int(sub.n_m3_same_direction.sum()),
                          n_m3_mapq_ge1=int(sub.n_m3_mapq_ge1.sum()),
                          n_m3_mapq_ge2=int(sub.n_m3_mapq_ge2.sum()),
                          n_contacts_all=int(sub.n_contacts_all.sum()),
                          margin3_retention=float(sub.y.sum() / max(sub.n_contacts_all.sum(), 1)),
                          rho_raw=rho))
    pd.DataFrame(srows).to_csv(f"{OUT}/r2_a_rows_summary.tsv", sep="\t", index=False)
    print("rows", len(df), "per window", df.groupby("window").size().to_dict(),
          "contacts", df.groupby("window").y.sum().to_dict(), flush=True)

    # model per window (same arm universe U)
    per_window = {}
    obs_rows = []
    for wn, _, _ in WINS:
        rows = rows_for_window(df, wn)
        f = fit_model(rows, U, True)
        na = fit_model(rows, U, False)
        ds = fit_model(rows, U, True, low_only=True)
        per_window[wn] = dict(rows=rows, full=f, noarm=na, diss=ds)
        obs_rows.append(dict(window=wn, kind="observed", top_full=f["top_coef"],
                             third_full=f["third_coef"], top_noarm=na["top_coef"],
                             third_noarm=na["third_coef"], top_diss=ds["top_ratio"],
                             third_diss=ds["third_ratio"], n_rows=len(rows),
                             n_contacts=int(sum(r["y"] for r in rows))))
        print("window", wn, "top_full", round(f["top_coef"], 4), "third", round(f["third_coef"], 4),
              "noarm", round(na["top_coef"], 4), "diss", round(ds["top_ratio"], 4), flush=True)

    # bootstrap: resample arms / chromosomes and refit all windows with common weights
    arms = U
    ai = {a: i for i, a in enumerate(arms)}
    chroms = sorted({sl.chrom_of(a) for a in arms})
    ci = {c: i for i, c in enumerate(chroms)}
    # precompute arrays per window
    arr = {}
    for wn, _, _ in WINS:
        rows = per_window[wn]["rows"]
        arr[wn] = (np.array([ai[r["a"]] for r in rows]),
                   np.array([ai[r["b"]] for r in rows]),
                   np.array([ci[sl.chrom_of(r["a"])] for r in rows]),
                   np.array([ci[sl.chrom_of(r["b"])] for r in rows]))
    NB = 200
    draw_rows = []
    for scheme in ("arm", "chromosome"):
        rng = np.random.default_rng(SEED + (0 if scheme == "arm" else 1))
        for t in range(NB):
            if scheme == "arm":
                c = np.bincount(rng.integers(0, len(arms), len(arms)), minlength=len(arms)).astype(float)
                wfun = lambda ra, rb, rca, rcb: c[ra] * c[rb]
            else:
                c = np.bincount(rng.integers(0, len(chroms), len(chroms)), minlength=len(chroms)).astype(float)
                wfun = lambda ra, rb, rca, rcb: c[rca] * c[rcb]
            rec = dict(scheme=scheme, draw=t)
            ok = True
            for wn, _, _ in WINS:
                ra, rb, rca, rcb = arr[wn]
                w = wfun(ra, rb, rca, rcb)
                keep = w > 0
                if keep.sum() < 50:
                    ok = False; break
                rr = [per_window[wn]["rows"][k] for k in np.where(keep)[0]]
                ww = w[keep]
                ua = sorted({r["a"] for r in rr} | {r["b"] for r in rr})
                f = fit_model(rr, ua, True, w=ww)
                na = fit_model(rr, ua, False, w=ww)
                rec[f"top_full_{wn}"] = f["top_coef"]
                rec[f"third_full_{wn}"] = f["third_coef"]
                rec[f"top_noarm_{wn}"] = na["top_coef"]
                rec[f"third_noarm_{wn}"] = na["third_coef"]
            if ok:
                draw_rows.append(rec)
    bd = pd.DataFrame(draw_rows)
    bd.to_csv(f"{OUT}/r2_distance_interaction_draws.tsv", sep="\t", index=False)

    out_rows = []
    # point/interaction rows
    f0 = per_window["0-100kb"]; f1 = per_window["100-600kb"]; f2 = per_window["600-1000kb"]
    obs_summary = dict(
        log_top_100_600=math.log(f1["full"]["top_coef"] / f0["full"]["top_coef"]),
        log_top_100_1000=math.log(f2["full"]["top_coef"] / f0["full"]["top_coef"]),
        log_top_600_1000=math.log(f2["full"]["top_coef"] / f1["full"]["top_coef"]),
        log_third_100_600=math.log(f1["full"]["third_coef"] / f0["full"]["third_coef"]),
        log_third_100_1000=math.log(f2["full"]["third_coef"] / f0["full"]["third_coef"]),
        log_full_noarm_0_100=math.log(f0["full"]["top_coef"] / f0["noarm"]["top_coef"]),
        log_full_noarm_100_600=math.log(f1["full"]["top_coef"] / f1["noarm"]["top_coef"]),
        log_full_noarm_600_1000=math.log(f2["full"]["top_coef"] / f2["noarm"]["top_coef"]),
    )
    obs_summary["log_full_noarm_0-100kb"] = obs_summary["log_full_noarm_0_100"]
    obs_summary["log_full_noarm_100-600kb"] = obs_summary["log_full_noarm_100_600"]
    obs_summary["log_full_noarm_600-1000kb"] = obs_summary["log_full_noarm_600_1000"]
    # per-window summary + bootstrap intervals
    for wn, _, _ in WINS:
        for q, dkey in (("top_full", ("full", "top_coef")), ("third_full", ("full", "third_coef")),
                        ("top_noarm", ("noarm", "top_coef")), ("third_noarm", ("noarm", "third_coef"))):
            col = f"{q}_{wn}"
            point = per_window[wn][dkey[0]][dkey[1]]
            for scheme in ("arm", "chromosome"):
                x = bd.loc[bd.scheme == scheme, col].dropna().values
                out_rows.append(dict(window=wn, scheme=scheme, quantity=q, observed=point,
                                     boot_median=float(np.median(x)),
                                     boot_lo=float(np.percentile(x, 2.5)),
                                     boot_hi=float(np.percentile(x, 97.5)), n=len(x)))
        # marginal vs conditional contrast per window
        lc = f"log_full_noarm_{wn}"
        for scheme in ("arm", "chromosome"):
            bs = bd[bd.scheme == scheme]
            x = (np.log(bs[f"top_full_{wn}"]) - np.log(bs[f"top_noarm_{wn}"])).dropna().values
            out_rows.append(dict(window=wn, scheme=scheme, quantity="log_full_minus_noarm",
                                 observed=obs_summary.get(lc, np.nan), boot_median=float(np.median(x)),
                                 boot_lo=float(np.percentile(x, 2.5)), boot_hi=float(np.percentile(x, 97.5)),
                                 n=len(x)))
    # interactions
    for name, a, b in (("log_top_mid_minus_near", "0-100kb", "100-600kb"),
                       ("log_top_far_minus_near", "0-100kb", "600-1000kb"),
                       ("log_top_far_minus_mid", "100-600kb", "600-1000kb"),
                       ("log_third_far_minus_near", "0-100kb", "600-1000kb")):
        var = "third" if "third" in name else "top"
        point = math.log(per_window[b]["full"][f"{var}_coef"] / per_window[a]["full"][f"{var}_coef"])
        for scheme in ("arm", "chromosome"):
            bs = bd[bd.scheme == scheme]
            x = (np.log(bs[f"{var}_full_{b}"]) - np.log(bs[f"{var}_full_{a}"])).dropna().values
            out_rows.append(dict(window=f"{a}_vs_{b}", scheme=scheme, quantity=name, observed=point,
                                 boot_median=float(np.median(x)),
                                 boot_lo=float(np.percentile(x, 2.5)),
                                 boot_hi=float(np.percentile(x, 97.5)), n=len(x)))
    # full/noarm contrast interactions (does arm-effect attenuation differ by distance?)
    for name, a, b in (("log_fullnoarm_far_minus_near", "0-100kb", "600-1000kb"),
                       ("log_fullnoarm_mid_minus_near", "0-100kb", "100-600kb")):
        point = obs_summary[f"log_full_noarm_{b}"] - obs_summary[f"log_full_noarm_{a}"]
        for scheme in ("arm", "chromosome"):
            bs = bd[bd.scheme == scheme]
            x = ((np.log(bs[f"top_full_{b}"]) - np.log(bs[f"top_noarm_{b}"])) -
                 (np.log(bs[f"top_full_{a}"]) - np.log(bs[f"top_noarm_{a}"]))).dropna().values
            out_rows.append(dict(window=f"{a}_vs_{b}", scheme=scheme, quantity=name, observed=point,
                                 boot_median=float(np.median(x)),
                                 boot_lo=float(np.percentile(x, 2.5)),
                                 boot_hi=float(np.percentile(x, 97.5)), n=len(x)))
    pd.DataFrame(out_rows).to_csv(f"{OUT}/r2_distance_interaction.tsv", sep="\t", index=False)
    print("wrote r2_distance_interaction.tsv", flush=True)


if __name__ == "__main__":
    main()
