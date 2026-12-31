#!/usr/bin/env python3
"""Reproduce the haploid B6+XY PHR mouse arm-level Mantel results and the contact-free
simulations (b6remap/contact*, b6remap/nocontact/contact_*), using the b6remap/phr_1Mb
arm-level distance matrix.

Writes tables/haploid_null_mantel.tsv.
"""
import collections, csv, os
import numpy as np
from scipy.stats import rankdata

B = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap"

def read_dist(p):
    rows = [l.rstrip("\n").split("\t") for l in open(p)]
    arms = rows[0][1:]
    d = {}
    for r in rows[1:]:
        for b, v in zip(arms, r[1:]):
            if v not in ("", "NA", "nan"):
                d[tuple(sorted((r[0], b)))] = float(v)
    return arms, d

def read_contact(p):
    acc = collections.defaultdict(list)
    for r in csv.DictReader(open(p), delimiter="\t"):
        if r["arm_a"] == r["arm_b"]:
            continue
        v = r.get("hic_contact_norm") or r.get("hic_contact_raw")
        if not v:
            continue
        acc[tuple(sorted((r["arm_a"], r["arm_b"])))].append(float(v))
    return {k: float(np.mean(v)) for k, v in acc.items()}

def mantel(x, y, perms=10000, seed=7):
    x = np.asarray(x, float); y = np.asarray(y, float)
    rx = rankdata(x); ry = rankdata(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    nx = np.sqrt(np.dot(rx, rx)); ny = np.sqrt(np.dot(ry, ry))
    obs = float(np.dot(rx, ry) / (nx * ny))
    rng = np.random.default_rng(seed); cnt = 0; null = np.empty(perms)
    for i in range(perms):
        v = float(np.dot(rx[rng.permutation(len(rx))], ry) / (nx * ny))
        null[i] = v; cnt += v >= obs
    lo, hi = np.percentile(null, [2.5, 97.5])
    return obs, (cnt + 1) / (perms + 1), lo, hi

def main():
    arms, dist = read_dist(f"{B}/phr_1Mb/similarity_1Mb/mouse.dist_matrix.tsv")
    variants = [
        ("haploid_contact_nomask", f"{B}/contact", "stage"),
        ("haploid_contact_raw_unbalanced", f"{B}/contact_raw", "stage"),
        ("haploid_contact_conv", f"{B}/contact_conv", "stage"),
        ("haploid_contact_sat0.25", f"{B}/contact_sat0.25", "stage"),
        ("haploid_contact_sat0.5", f"{B}/contact_sat0.5", "stage"),
        ("haploid_contact_sat0.9", f"{B}/contact_sat0.9", "stage"),
    ]
    stage_files = ["leptotene", "zygotene", "pachytene", "diplotene"]
    rows = []
    for label, d, mode in variants:
        for st in stage_files:
            f = f"{d}/mouse_{st}_phr_20000bp_seqlevel.tsv"
            if not os.path.exists(f):
                continue
            con = read_contact(f)
            keys = sorted(k for k in con if k in dist)
            x = [1 - dist[k] for k in keys]; y = [con[k] for k in keys]
            if len(keys) < 5 or len(set(y)) < 2 or len(set(x)) < 2:
                continue
            obs, p, lo, hi = mantel(x, y)
            rows.append(dict(variant=label, stage=st, res_kb=20, n_arms=len({a for k in keys for a in k}),
                             n_arm_pairs=len(keys), n_sim_gt0=int(sum(v > 0 for v in x)),
                             rho=round(obs, 4), p_perm=p, ci_lo=round(lo, 4), ci_hi=round(hi, 4)) )
    # contact-free simulations
    nulls = [
        ("contactfree_far", f"{B}/nocontact/contact_far", "far"),
        ("contactfree_far_sat0.25", f"{B}/nocontact/contact_far_sat0.25", "far"),
        ("contactfree_far_sat0.5", f"{B}/nocontact/contact_far_sat0.5", "far"),
        ("contactfree_far_sat0.9", f"{B}/nocontact/contact_far_sat0.9", "far"),
        ("contactfree_near", f"{B}/nocontact/contact_near", "near"),
        ("contactfree_near_sat0.25", f"{B}/nocontact/contact_near_sat0.25", "near"),
        ("contactfree_near_sat0.5", f"{B}/nocontact/contact_near_sat0.5", "near"),
        ("contactfree_near_sat0.9", f"{B}/nocontact/contact_near_sat0.9", "near"),
    ]
    for label, d, st in nulls:
        f = f"{d}/mouse_{st}_phr_20000bp_seqlevel.tsv"
        if not os.path.exists(f):
            print("missing", f); continue
        con = read_contact(f)
        keys = sorted(k for k in con if k in dist)
        x = [1 - dist[k] for k in keys]; y = [con[k] for k in keys]
        if len(keys) < 5 or len(set(y)) < 2 or len(set(x)) < 2:
            continue
        obs, p, lo, hi = mantel(x, y)
        rows.append(dict(variant=label, stage=st, res_kb=20, n_arms=len({a for k in keys for a in k}),
                         n_arm_pairs=len(keys), n_sim_gt0=int(sum(v > 0 for v in x)),
                         rho=round(obs, 4), p_perm=p, ci_lo=round(lo, 4), ci_hi=round(hi, 4)))
    cols = ["variant", "stage", "res_kb", "n_arms", "n_arm_pairs", "n_sim_gt0", "rho", "p_perm", "ci_lo", "ci_hi"]
    os.makedirs("tables", exist_ok=True)
    with open("tables/haploid_null_mantel.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r[c]) for c in cols) + "\n")
    for r in rows:
        print(r["variant"], r["stage"], r["n_arm_pairs"], r["rho"], r["p_perm"])

if __name__ == "__main__":
    main()
