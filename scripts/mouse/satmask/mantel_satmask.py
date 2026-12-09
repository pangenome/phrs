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
usage: mantel_satmask.py --dist DIST_TSV --contact-dir DIR --label NAME --out OUT.json [--perms 10000]
"""
import argparse, csv, json, sys, time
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dist", required=True); ap.add_argument("--contact-dir", required=True)
    ap.add_argument("--label", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--perms", type=int, default=10000)
    a = ap.parse_args()
    log(f"label {a.label}, dist {a.dist}, contact dir {a.contact_dir}, perms {a.perms}, seed 20260518")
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
            log(f"  {stage} {res}: {len(keys)} arm pairs in both, {len(miss)} contact arm pairs not in the distance matrix")
            if len(keys) < 20:
                raise SystemExit(f"FATAL {stage} {res}: only {len(keys)} arm pairs")
            obs, p, lo, hi, mu, arg = mantel([1.0 - dist[k] for k in keys], [con[k] for k in keys], a.perms, rng)
            res_out[f"{stage}_{res // 1000}kb"] = dict(rho=round(obs, 4), rho_argsort=round(arg, 4), p_perm=p, null_mean=round(mu, 4),
                                                        ci95=[round(lo, 4), round(hi, 4)], n_arm_pairs=len(keys))
            log(f"{a.label} {stage:10s} {res // 1000:>2d}kb n={len(keys):3d} rho={obs:+.4f} (argsort {arg:+.4f}) p={p:.5f} null mean {mu:+.4f} perm95 [{lo:+.4f},{hi:+.4f}]")
    Path(a.out).write_text(json.dumps(res_out, indent=2) + "\n")
    log(f"wrote {a.out}")


if __name__ == "__main__":
    main()
