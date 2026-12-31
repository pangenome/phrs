#!/usr/bin/env python3
"""Reproduce the mouse four-stage arm-level Mantel analysis and satellite-masking variants.

Reads the published arm-level distance matrix (gate/mouse.dist_matrix.tsv) and the fixed
masked-PHR distance matrix (masked_v3/mouse.dist_matrix.tsv), together with the contact tables
of all variants used in scripts/mouse/satmask/mantel_all_summary.tsv.  Statistic: Spearman
between 1-distance and mean hic_contact_norm over the PHR pairs of an arm pair, with
average ranks (scipy.stats.rankdata), permutation p over row permutations, seed 20260518.
Also reproduces mantel_unmasked_on_satpairs.tsv (318 arm pairs) and the arm-permutation
p-values of mantel_arm_permutation.py for the main variants.

Writes tables/mantel_reproduction.tsv, tables/mantel_unmasked_on_satpairs.tsv,
tables/mantel_arm_permutation.tsv.
"""
import argparse, collections, csv, json, os
import numpy as np
from scipy.stats import rankdata

M = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask"
REPO = "/home/erikg/phrs"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
VARIANTS = [
    ("nomask", "gate", "contact_nomask"),
    ("sat025_orig", "gate", "contact_sat025_origphr"),
    ("sat050_orig", "gate", "contact_sat_origphr"),
    ("sat090_orig", "gate", "contact_sat090_origphr"),
    ("seqmask", "masked_v3", "contact_nomask"),
    ("both025", "masked_v3", "contact_sat025_maskedphr_v3"),
    ("both050", "masked_v3", "contact_sat050_maskedphr_v3"),
    ("both090", "masked_v3", "contact_sat090_maskedphr_v3"),
]
PAIR_TYPES = ("all", "pp", "qq", "pq")


def read_dist(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    arms = rows[0][1:]
    d = {}
    for r in rows[1:]:
        for b, v in zip(arms, r[1:]):
            if v not in ("", "NA", "nan"):
                d[(r[0], b)] = float(v)
    return arms, d


def read_contact(path, col="hic_contact_norm"):
    acc = collections.defaultdict(list)
    n = nself = nempty = 0
    for r in csv.DictReader(open(path), delimiter="\t"):
        n += 1
        a, b = r["arm_a"], r["arm_b"]
        if a == b:
            nself += 1; continue
        v = r.get(col) or r.get("hic_contact_raw")
        if not v:
            nempty += 1; continue
        acc[tuple(sorted((a, b)))].append(float(v))
    return {k: float(np.mean(v)) for k, v in acc.items()}, n, nself, nempty


def pair_type(k):
    return "".join(sorted((k[0].rsplit("_", 1)[1], k[1].rsplit("_", 1)[1])))


def mantel(x, y, perms, rng):
    x = np.asarray(x, dtype=float); y = np.asarray(y, dtype=float)
    rx = rankdata(x); ry = rankdata(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    nx = np.sqrt(np.dot(rx, rx)); ny = np.sqrt(np.dot(ry, ry))
    obs = float(np.dot(rx, ry) / (nx * ny))
    n = len(x); cnt = 0; null = np.empty(perms)
    for i in range(perms):
        v = float(np.dot(rx[rng.permutation(n)], ry) / (nx * ny))
        null[i] = v; cnt += v >= obs
    lo, hi = np.percentile(null, [2.5, 97.5])
    return obs, (cnt + 1) / (perms + 1), float(lo), float(hi), float(null.mean())


def load_ref():
    ref = {}
    for r in csv.DictReader(open(f"{REPO}/scripts/mouse/satmask/mantel_all_summary.tsv"), delimiter="\t"):
        key = (r["variant"], r["pairs"], r["stage"], int(r["res_kb"]))
        ref[key] = (None if r["rho"] in ("", "None") else float(r["rho"]),
                    None if r["p_perm"] in ("", "None") else float(r["p_perm"]),
                    int(r["n_arm_pairs"]), int(r["n_similarity_above_0"]))
    return ref


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--perms", type=int, default=10000)
    ap.add_argument("--outdir", default="tables")
    ap.add_argument("--skip-both", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    ref = load_ref()
    rng = np.random.default_rng(20260518)
    rows = []
    for variant, ddir, cdir in VARIANTS:
        arms, dist = read_dist(f"{M}/{ddir}/mouse.dist_matrix.tsv")
        for pairs in PAIR_TYPES:
            for stage in STAGES:
                for res in (20000, 50000):
                    con, nrows, nself, nempty = read_contact(f"{M}/{cdir}/mouse_{stage}_phr_{res}bp_seqlevel.tsv")
                    keys = [k for k in con if k in dist and k[0] != k[1]]
                    if pairs != "all":
                        keys = [k for k in keys if pair_type(k) == pairs]
                    below = len(keys) < 20
                    if len(keys) < 3 or len(set(con[k] for k in keys)) < 2 or len(set(1 - dist[k] for k in keys)) < 2:
                        rows.append(dict(variant=variant, pairs=pairs, stage=stage, res_kb=res // 1000,
                                         n_arm_pairs=len(keys), n_similarity_above_0=int(sum(1 - dist[k] > 0 for k in keys)),
                                         rho="", p_perm="", ci_lo="", ci_hi="", ref_rho="", ref_p="", rho_match="",
                                         below_20=below))
                        continue
                    x = [1.0 - dist[k] for k in keys]; y = [con[k] for k in keys]
                    obs, p, lo, hi, mu = mantel(x, y, a.perms, rng)
                    rk = ref.get((variant, pairs, stage, res // 1000))
                    rrho, rp = (rk[0], rk[1]) if rk else (None, None)
                    rows.append(dict(variant=variant, pairs=pairs, stage=stage, res_kb=res // 1000,
                                     n_arm_pairs=len(keys), n_similarity_above_0=int(sum(1 - dist[k] > 0 for k in keys)),
                                     rho=round(obs, 4), p_perm=p, ci_lo=round(lo, 4), ci_hi=round(hi, 4),
                                     ref_rho="" if rrho is None else rrho, ref_p="" if rp is None else rp,
                                     rho_match=(rrho is not None and abs(round(obs, 4) - round(rrho, 4)) < 1e-9),
                                     below_20=below))
    cols = ["variant", "pairs", "stage", "res_kb", "n_arm_pairs", "n_similarity_above_0", "rho",
            "p_perm", "ci_lo", "ci_hi", "ref_rho", "ref_p", "rho_match", "below_20"]
    with open(f"{a.outdir}/mantel_reproduction.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r[c]) for c in cols) + "\n")
    nbad = sum(1 for r in rows if r["rho_match"] is False)
    print("mantel rows", len(rows), "rho mismatches", nbad)
    if nbad:
        for r in rows:
            if r["rho_match"] is False:
                print("DIFF", r)

    # --- 318 arm pairs: unmasked contact vs sat050-dropped contact on the same arm pairs
    arms, dist = read_dist(f"{M}/gate/mouse.dist_matrix.tsv")
    out = ["stage\tres_kb\tn_arm_pairs\trho_unmasked\tp_unmasked\trho_sat_dropped\tp_sat_dropped\tref_unmasked\tref_sat"]
    ref_un = {}
    for r in csv.DictReader(open(f"{REPO}/scripts/mouse/satmask/mantel_unmasked_on_satpairs.tsv"), delimiter="\t"):
        ref_un[(r["stage"], int(r["res_kb"]))] = (float(r["rho_unmasked"]), float(r["rho_sat_dropped"]))
    rng2 = np.random.default_rng(20260518)
    for stage in STAGES:
        f = f"mouse_{stage}_phr_20000bp_seqlevel.tsv"
        sat, *_ = read_contact(f"{M}/contact_sat_origphr/{f}")
        un, *_ = read_contact(f"{M}/contact_nomask/{f}")
        keys = sorted(k for k in sat if k in dist and k[0] != k[1])
        missing = [k for k in keys if k not in un]
        if missing:
            raise SystemExit(f"FATAL {stage}: {len(missing)} arm pairs missing unmasked contact")
        x = [1.0 - dist[k] for k in keys]
        ou, pu = mantel(x, [un[k] for k in keys], 10000, rng2)[:2]
        osat, ps = mantel(x, [sat[k] for k in keys], 10000, rng2)[:2]
        ru, rs = ref_un[(stage, 20)]
        out.append(f"{stage}\t20\t{len(keys)}\t{ou:.4f}\t{pu:.5f}\t{osat:.4f}\t{ps:.5f}\t{ru}\t{rs}")
        print(f"318 {stage}: n={len(keys)} unmasked {ou:.4f} vs sat050 {osat:.4f} (ref {ru}/{rs})")
    open(f"{a.outdir}/mantel_unmasked_on_satpairs.tsv", "w").write("\n".join(out) + "\n")

    # --- arm-permutation p-values, as in scripts/mouse/satmask/mantel_arm_permutation.py
    out = ["variant\tstage\tres_kb\tn_arms\tn_pairs\trho\tp1_arms\tp2_arms\tp1_pairs\tp2_pairs"]
    ST = STAGES
    for variant, ddir, cdir in VARIANTS:
        arms, dist = read_dist(f"{M}/{ddir}/mouse.dist_matrix.tsv")
        for stage in ST:
            for res in (20000, 50000):
                rng3 = np.random.default_rng(7)  # reference mantel_arm_permutation.py seeds per row
                con, *_ = read_contact(f"{M}/{cdir}/mouse_{stage}_phr_{res}bp_seqlevel.tsv")
                K = [k for k in con if k in dist and k[0] != k[1]]
                A = sorted({x for k in K for x in k}); ix = {x: i for i, x in enumerate(A)}; n = len(A)
                S = np.full((n, n), np.nan)
                for x in A:
                    for y in A:
                        if x != y and (x, y) in dist: S[ix[x], ix[y]] = 1 - dist[(x, y)]
                I = np.array([ix[k[0]] for k in K]); J = np.array([ix[k[1]] for k in K])
                ry = rankdata([con[k] for k in K]); ry = ry - ry.mean(); ny = np.sqrt(np.dot(ry, ry))
                def f(M):
                    rx = rankdata(M[I, J]); rx = rx - rx.mean()
                    return float(np.dot(rx, ry) / (np.sqrt(np.dot(rx, rx)) * ny))
                obs = f(S)
                N = np.array([f(S[np.ix_(q, q)]) for q in (rng3.permutation(n) for _ in range(10000))])
                rx = rankdata(S[I, J]); rx = rx - rx.mean(); nx = np.sqrt(np.dot(rx, rx))
                Q = np.array([float(np.dot(rx[rng3.permutation(len(rx))], ry) / (nx * ny)) for _ in range(10000)])
                out.append("\t".join(map(str, (variant, stage, res, n, len(K), round(obs, 4),
                            (1 + (N >= obs - 1e-12).sum()) / 10001, (1 + (abs(N) >= abs(obs) - 1e-12).sum()) / 10001,
                            (1 + (Q >= obs - 1e-12).sum()) / 10001, (1 + (abs(Q) >= abs(obs) - 1e-12).sum()) / 10001))))
    open(f"{a.outdir}/mantel_arm_permutation.tsv", "w").write("\n".join(out) + "\n")
    print("wrote tables")


if __name__ == "__main__":
    main()
