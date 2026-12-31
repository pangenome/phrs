#!/usr/bin/env python3
"""Diploid masked-cell sensitivity to exposure: Mantel tests after requiring a
minimum number of retained bin pairs per arm pair.

Reads tables/r2_diploid_cell_exposure_reads.tsv (arm pair x stage reads, same_dir,
exposure).  For each exposure threshold, stage and pair kind, compute:
  - all retained reads per retained bin pair
  - ligation-like (same telomere direction) reads per retained bin pair
  - opposite-direction reads per retained bin pair
on cells with exposure >= threshold, retaining valid zero-contact cells.

Writes tables/r2_diploid_exposure_threshold_mantel.tsv
"""
import collections, csv
import numpy as np
from scipy.stats import rankdata

TAB = "tables"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
THRESH = [1, 2, 5, 10, 20, 50]


def mantel(x, y, perms=5000, seed=7, chunk=1000):
    x = np.asarray(x, float); y = np.asarray(y, float)
    if len(x) < 5 or len(set(x)) < 2 or len(set(y)) < 2:
        return None
    rx = rankdata(x); ry = rankdata(y)
    rxc = rx - rx.mean(); ryc = ry - ry.mean()
    den = np.sqrt(np.dot(rxc, rxc) * np.dot(ryc, ryc))
    if den == 0:
        return None
    obs = float(np.dot(rxc, ryc) / den)
    rng = np.random.default_rng(seed); cnt = 0; null = []
    n = len(rxc); done = 0
    while done < perms:
        m = min(chunk, perms - done)
        idx = np.argsort(rng.random((m, n)), axis=1)
        vals = (ryc[idx] @ rxc) / den
        null.append(vals); cnt += int((vals >= obs).sum()); done += m
    null = np.concatenate(null)
    return obs, (cnt + 1) / (perms + 1), float(np.percentile(null, 2.5)), float(np.percentile(null, 97.5))


def main():
    rows = list(csv.DictReader(open(f"{TAB}/r2_diploid_cell_exposure_reads.tsv"), delimiter="\t"))
    for r in rows:
        for k in ("reads", "same_dir", "same_strand", "exposure_bins", "exposure_keep50_bins", "exposure_all_bins"):
            r[k] = int(r[k])
        r["similarity"] = float(r["similarity"])
    by = collections.defaultdict(dict)
    for r in rows:
        by[(r["stage"], r["subset"])][(r["arm_a"], r["arm_b"])] = r
    out = []
    for st in STAGES:
        for subset, expkey in (("sat050_retained", "exposure_keep50_bins"), ("all", "exposure_all_bins")):
            cells = by[(st, subset)]
            for T in THRESH:
                ks = [k for k, r in cells.items() if r[expkey] >= T]
                if len(ks) < 5:
                    continue
                x = [cells[k]["similarity"] for k in ks]
                for metric in ("reads", "same_dir", "opposite_dir"):
                    if metric == "reads":
                        y = [cells[k]["reads"] / cells[k][expkey] for k in ks]
                    elif metric == "same_dir":
                        y = [cells[k]["same_dir"] / cells[k][expkey] for k in ks]
                    else:
                        y = [(cells[k]["reads"] - cells[k]["same_dir"]) / cells[k][expkey] for k in ks]
                    for pt in ("all", "pp", "pq", "qq"):
                        kk = ks if pt == "all" else [k for k in ks if "".join(sorted((k[0][-1], k[1][-1]))) == pt]
                        if len(kk) < 5:
                            continue
                        xx = [cells[k]["similarity"] for k in kk]
                        if metric == "opposite_dir":
                            yy = [(cells[k]["reads"] - cells[k]["same_dir"]) / cells[k][expkey] for k in kk]
                        else:
                            yy = [cells[k][metric] / cells[k][expkey] for k in kk]
                        res = mantel(xx, yy)
                        if res is None:
                            continue
                        obs, p, lo, hi = res
                        out.append(dict(stage=st, subset=subset, exposure_min_bins=T, metric=metric,
                                        pair_kind=pt, n_arm_pairs=len(kk),
                                        n_nonzero=int(sum(v > 0 for v in yy)),
                                        reads_sum=int(sum(cells[k]["reads"] if metric == "reads" else
                                                          cells[k]["same_dir"] if metric == "same_dir" else
                                                          cells[k]["reads"] - cells[k]["same_dir"] for k in kk)),
                                        rho=round(obs, 4), p_perm=p,
                                        ci_lo=round(lo, 4), ci_hi=round(hi, 4)))
    cols = ["stage", "subset", "exposure_min_bins", "metric", "pair_kind", "n_arm_pairs",
            "n_nonzero", "reads_sum", "rho", "p_perm", "ci_lo", "ci_hi"]
    with open(f"{TAB}/r2_diploid_exposure_threshold_mantel.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in out:
            o.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("rows", len(out))


if __name__ == "__main__":
    main()
