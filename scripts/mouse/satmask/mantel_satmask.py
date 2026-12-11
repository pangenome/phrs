#!/usr/bin/env python3
"""Arm-level Mantel test, mouse sequence similarity vs meiotic Hi-C contact, with the exact logic of
scripts/hic/mantel_mouse_d_m5.py (published numbers), but with the distance matrix and the per-PHR-pair contact
tables given as arguments, so that the satellite-masked variants run through the same code.
Statistic: Spearman between arm-pair similarity (1 - distance) and the mean hic_contact_norm of the PHR pairs of that
arm pair; row permutation of the rank vector; RNG seed 20260518.
Ranks: average ranks for ties (scipy rankdata), not argsort(argsort()) as in the published script. 129 of the 344 arm
pairs have similarity 0, and argsort breaks those ties in an order that depends on the numpy build, so the published
statistic is not reproducible (pachytene 20 kb: 0.6259 published, 0.5942 numpy 1.26.4, 0.6198 numpy 2.0-2.4 on
x86_64, 0.6289 with average ranks). The argsort value of this machine is also printed (rho_argsort) for reference.
usage: mantel_satmask.py --dist DIST_TSV --contact-dir DIR --label NAME --out OUT.json [--perms 10000] [--pairs all|pp|qq|pq] [--allow-below]
--pairs restricts the test to arm pairs of two p arms (pp), two q arms (qq) or one of each (pq).
Below 20 arm pairs the run stops, unless --allow-below: then n and rho are reported with below_threshold true, and for
n <= 9 also the exact permutation p over all n! orderings.
"""
import argparse, csv, itertools, json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
log = lambda m: print(time.strftime("%Y-%m-%d %H:%M:%S"), m, file=sys.stderr, flush=True)


def read_dist(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    arms = rows[0][1:]
    d = {}
    for r in rows[1:]:
        for b, v in zip(arms, r[1:]):
            if v not in ("", "NA", "nan"):
                d[(r[0], b)] = float(v)
    return arms, d


def read_contact(path):
    acc = {}
    n = nself = nempty = 0
    for r in csv.DictReader(open(path), delimiter="\t"):
        n += 1
        a, b = r["arm_a"], r["arm_b"]
        if a == b:
            nself += 1; continue
        v = r.get("hic_contact_norm") or r.get("hic_contact_raw")
        if not v:
            nempty += 1; continue
        acc.setdefault((a, b) if a < b else (b, a), []).append(float(v))
    log(f"  {path}: {n} PHR pairs, {nself} same-arm dropped, {nempty} without contact dropped, {len(acc)} arm pairs")
    return {k: float(np.mean(v)) for k, v in acc.items()}


def mantel(x, y, perms, rng):
    x = np.asarray(x); y = np.asarray(y)
    rx = rankdata(x); ry = rankdata(y)
    obs = np.corrcoef(rx, ry)[0, 1]
    cnt = 0; null = []
    for _ in range(perms):
        r = np.corrcoef(rx[rng.permutation(len(x))], ry)[0, 1]
        null.append(r); cnt += r >= obs
    null = np.asarray(null)
    lo, hi = np.percentile(null, [2.5, 97.5])
    arg = np.corrcoef(np.argsort(np.argsort(x)), np.argsort(np.argsort(y)))[0, 1]
    return obs, (cnt + 1) / (perms + 1), lo, hi, float(null.mean()), arg


def exact_p(x, y):
    rx = rankdata(x); ry = rankdata(y); obs = np.corrcoef(rx, ry)[0, 1]
    ge = sum(np.corrcoef(rx[list(q)], ry)[0, 1] >= obs - 1e-12 for q in itertools.permutations(range(len(x))))
    return ge / math.factorial(len(x))


def pair_type(k):
    return "".join(sorted(arm.rsplit("_", 1)[1] for arm in k))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dist", required=True); ap.add_argument("--contact-dir", required=True)
    ap.add_argument("--label", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--perms", type=int, default=10000)
    ap.add_argument("--pairs", choices=["all", "pp", "qq", "pq"], default="all")
    ap.add_argument("--allow-below", action="store_true")
    a = ap.parse_args()
    log(f"label {a.label}, dist {a.dist}, contact dir {a.contact_dir}, perms {a.perms}, seed 20260518, pairs {a.pairs}, allow below 20 {a.allow_below}")
    rng = np.random.default_rng(20260518)
    arms, dist = read_dist(a.dist)
    log(f"  {len(arms)} arms in the distance matrix")
    res_out = {}
    for stage in STAGES:
        for res in (20000, 50000):
            f = Path(a.contact_dir) / f"mouse_{stage}_phr_{res}bp_seqlevel.tsv"
            if not f.exists():
                raise SystemExit(f"FATAL missing contact table {f}")
            con = read_contact(f)
            keys = [k for k in con if k in dist and k[0] != k[1]]
            miss = [k for k in con if k not in dist]
            nall = len(keys)
            if a.pairs != "all":
                keys = [k for k in keys if pair_type(k) == a.pairs]
            log(f"  {stage} {res}: {nall} arm pairs in both, {len(keys)} of type {a.pairs}, {len(miss)} contact arm pairs not in the distance matrix")
            below = len(keys) < 20
            if below and not a.allow_below:
                raise SystemExit(f"FATAL {stage} {res}: only {len(keys)} arm pairs")
            key = f"{stage}_{res // 1000}kb"
            if len(keys) < 3:
                res_out[key] = dict(n_arm_pairs=len(keys), below_threshold=True, rho=None)
                log(f"{a.label} {stage:10s} {res // 1000:>2d}kb n={len(keys):3d} BELOW 20, too few arm pairs for a correlation"); continue
            x = [1.0 - dist[k] for k in keys]; y = [con[k] for k in keys]
            if len(set(x)) < 2 or len(set(y)) < 2:
                res_out[key] = dict(n_arm_pairs=len(keys), below_threshold=below, rho=None, n_distinct_similarity=len(set(x)))
                log(f"{a.label} {stage:10s} {res // 1000:>2d}kb n={len(keys):3d} constant similarity or contact, rho undefined"); continue
            obs, p, lo, hi, mu, arg = mantel(x, y, a.perms, rng)
            ex = exact_p(x, y) if below and len(keys) <= 9 else None
            res_out[key] = dict(rho=round(obs, 4), rho_argsort=round(arg, 4), p_perm=p, p_exact=ex, null_mean=round(mu, 4),
                                ci95=[round(lo, 4), round(hi, 4)], n_arm_pairs=len(keys), below_threshold=below,
                                n_similarity_above_0=int(sum(v > 0 for v in x)))
            log(f"{a.label} {stage:10s} {res // 1000:>2d}kb n={len(keys):3d} (similarity>0: {sum(v > 0 for v in x)}) rho={obs:+.4f} (argsort {arg:+.4f}) p={p:.5f}"
                + (f" exact p={ex:.5f}" if ex is not None else "") + f" null mean {mu:+.4f} perm95 [{lo:+.4f},{hi:+.4f}]" + (" BELOW 20" if below else ""))
    Path(a.out).write_text(json.dumps(res_out, indent=2) + "\n")
    log(f"wrote {a.out}")


if __name__ == "__main__":
    main()
