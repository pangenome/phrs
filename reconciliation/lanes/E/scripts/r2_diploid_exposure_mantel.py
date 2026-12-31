#!/usr/bin/env python3
"""Diploid masked-cell exposure, raw supporting-read counts and Mantel tests.

Combines per-run PHR-PHR aggregate counts (r2_extract_diploid_phr.py) with the
diploid PHR bin exposures from r2_diploid_phr_intervals.tsv.  For each arm pair,
exposure is the number of 20-kb bin pairs over all haplotype PHR-sequence pairs
on different chromosomes; retained exposure after sat050 masking counts only
bin pairs in which both bins have <50% satellite sequence.  Raw supporting-read
rates are reads per retained bin pair (zero-contact cells kept).

Writes:
  tables/r2_diploid_cell_exposure_reads.tsv  per arm pair x stage, reads/exposure
  tables/r2_diploid_raw_mantel.tsv            Mantel on positive-exposure cells
"""
import collections, csv, os
import numpy as np
from scipy.stats import rankdata

M = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask"
INT = "tables/r2_diploid_phr_intervals.tsv"
TGT = "tables/r2_target_cells.tsv"
WORK = "work"
TAB = "tables"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
RUNS = [f"{s}_rep{r}" for s in STAGES for r in (1, 2)]


def read_dist(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    arms = rows[0][1:]
    d = {}
    for r in rows[1:]:
        for b, v in zip(arms, r[1:]):
            if v not in ("", "NA", "nan"):
                d[tuple(sorted((r[0], b)))] = float(v)
    return arms, d


def mantel(x, y, perms=10000, seed=7, chunk=2000):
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
    phr = list(csv.DictReader(open(INT), delimiter="\t"))
    for r in phr:
        for k in ("bins_20k", "bins_keep50", "bins_sat50"):
            r[k] = int(r[k])
    arms, dist = read_dist(f"{M}/gate/mouse.dist_matrix.tsv")
    by_arm = collections.defaultdict(list)
    for r in phr:
        by_arm[r["arm"]].append(r)
    # all inter-chromosomal arm pairs (also include pairs with zero PHR sequences? none)
    all_arms = sorted(set(arms) & set(by_arm))
    arm_keys = []
    for i, a in enumerate(all_arms):
        for b in all_arms[i + 1:]:
            if a[:-2] != b[:-2]:
                arm_keys.append((a, b))
    exposure = {}
    for k in arm_keys:
        a, b = k
        exp_all = exp_keep = 0
        nseq = nseq_keep = 0
        for sa in by_arm[a]:
            for sb in by_arm[b]:
                exp_all += sa["bins_20k"] * sb["bins_20k"]
                nseq += 1
                kp = sa["bins_keep50"] * sb["bins_keep50"]
                exp_keep += kp
                if kp > 0:
                    nseq_keep += 1
        exposure[k] = dict(exp_all_bins=exp_all, exp_keep50_bins=exp_keep,
                           n_seqpairs=nseq, n_seqpairs_keep50=nseq_keep)

    # aggregate counts per run
    agg = {}
    for run in RUNS:
        f = f"{WORK}/r2_phr_aggregate_{run}.tsv"
        if not os.path.exists(f):
            continue
        for r in csv.DictReader(open(f), delimiter="\t"):
            k = tuple(sorted((r["arm_a"], r["arm_b"])))
            agg[(run, k, r["subset"])] = r
    # per stage sums over replicates (reads summed)
    stage_counts = {}
    SUBSETS = ("all", "sat050_retained", "sat050_masked")
    for st in STAGES:
        for k in arm_keys:
            for sub in SUBSETS:
                tot = collections.Counter()
                for rep in (1, 2):
                    r = agg.get((f"{st}_rep{rep}", k, sub))
                    if r:
                        for c in ("reads", "same_dir", "same_strand", "both_sat_bins", "one_sat_bin"):
                            tot[c] += int(r[c])
                stage_counts[(st, k, sub)] = tot

    def subset_value(st, k, sub, name):
        c = stage_counts[(st, k, sub)]
        if name == "reads": return c["reads"]
        if name == "same_dir": return c["same_dir"]
        if name == "opposite_dir": return c["reads"] - c["same_dir"]
        if name == "same_strand": return c["same_strand"]
        if name == "opposite_strand": return c["reads"] - c["same_strand"]
        raise ValueError(name)

    target_reason = {}
    for r in csv.DictReader(open(TGT), delimiter="\t"):
        if r["selected"] == "1":
            target_reason[tuple(sorted((r["arm_a"], r["arm_b"])))] = r["selection_reason"]

    crows = []
    for st in STAGES:
        for k in arm_keys:
            sim = 1 - dist[k]
            pk = "".join(sorted((k[0][-1], k[1][-1])))
            e = exposure[k]
            for sub in ("all", "sat050_retained"):
                c = stage_counts[(st, k, sub)]
                exp = e["exp_keep50_bins"] if sub == "sat050_retained" else e["exp_all_bins"]
                rate = (c["reads"] / exp) if exp > 0 else ""
                crows.append(dict(
                    stage=st, arm_a=k[0], arm_b=k[1], pair_kind=pk, similarity=round(sim, 6),
                    subset=sub, reads=c["reads"], same_dir=c["same_dir"], same_strand=c["same_strand"],
                    exposure_bins=exp, exposure_keep50_bins=e["exp_keep50_bins"],
                    exposure_all_bins=e["exp_all_bins"],
                    n_seqpairs=e["n_seqpairs"], n_seqpairs_keep50=e["n_seqpairs_keep50"],
                    raw_rate_per_bin_pair=round(rate, 8) if rate != "" else "",
                    selected_target=int(k in target_reason), selection_reason=target_reason.get(k, "")))
    cols = ["stage", "arm_a", "arm_b", "pair_kind", "similarity", "subset", "reads", "same_dir",
            "same_strand", "exposure_bins", "exposure_keep50_bins", "exposure_all_bins",
            "n_seqpairs", "n_seqpairs_keep50", "raw_rate_per_bin_pair", "selected_target", "selection_reason"]
    with open(f"{TAB}/r2_diploid_cell_exposure_reads.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in crows:
            o.write("\t".join(str(r[c]) for c in cols) + "\n")

    # Mantel on positive-exposure cells, retaining zero-contact cells
    mrows = []
    MANTEL_SUBSETS = [
        ("all", "reads", "exp_all_bins"),
        ("all_same_dir", "same_dir", "exp_all_bins"),
        ("all_opposite_dir", "opposite_dir", "exp_all_bins"),
        ("sat050_retained", "reads", "exp_keep50_bins"),
        ("sat050_retained_same_dir", "same_dir", "exp_keep50_bins"),
        ("sat050_retained_opposite_dir", "opposite_dir", "exp_keep50_bins"),
        ("sat050_retained_same_strand", "same_strand", "exp_keep50_bins"),
        ("sat050_retained_opposite_strand", "opposite_strand", "exp_keep50_bins"),
    ]
    for st in STAGES:
        for sub_label, metric, expkey in MANTEL_SUBSETS:
            base_sub = "all" if sub_label.startswith("all") else "sat050_retained"
            for pt in ("all", "pp", "pq", "qq"):
                keys = [k for k in arm_keys if exposure[k][expkey] > 0]
                if pt != "all":
                    keys = [k for k in keys if "".join(sorted((k[0][-1], k[1][-1]))) == pt]
                if len(keys) < 5:
                    mrows.append(dict(stage=st, subset=sub_label, pair_kind=pt, n_arm_pairs=len(keys),
                                      n_arms=len({a for k in keys for a in k}),
                                      n_nonzero=int(sum(subset_value(st, k, base_sub, metric) > 0 for k in keys)),
                                      n_sim_gt0=int(sum(1 - dist[k] > 0 for k in keys)),
                                      rho="", p_perm="", ci_lo="", ci_hi="",
                                      reads_sum=int(sum(subset_value(st, k, base_sub, metric) for k in keys))))
                    continue
                x = [1 - dist[k] for k in keys]
                y = [subset_value(st, k, base_sub, metric) / exposure[k][expkey] for k in keys]
                res = mantel(x, y)
                obs, p, lo, hi = res if res else ("", "", "", "")
                mrows.append(dict(stage=st, subset=sub_label, pair_kind=pt, n_arm_pairs=len(keys),
                                  n_arms=len({a for k in keys for a in k}),
                                  n_nonzero=int(sum(v > 0 for v in y)),
                                  n_sim_gt0=int(sum(v > 0 for v in x)),
                                  rho=round(obs, 4) if obs != "" else "",
                                  p_perm=p, ci_lo=round(lo, 4) if lo != "" else "",
                                  ci_hi=round(hi, 4) if hi != "" else "",
                                  reads_sum=int(sum(subset_value(st, k, base_sub, metric) for k in keys))))
    mcols = ["stage", "subset", "pair_kind", "n_arm_pairs", "n_arms", "n_nonzero", "n_sim_gt0",
             "rho", "p_perm", "ci_lo", "ci_hi", "reads_sum"]
    with open(f"{TAB}/r2_diploid_raw_mantel.tsv", "w") as o:
        o.write("\t".join(mcols) + "\n")
        for r in mrows:
            o.write("\t".join(str(r[c]) for c in mcols) + "\n")
    print("cell rows", len(crows), "mantel rows", len(mrows))
    for r in mrows:
        if r["pair_kind"] == "all":
            print(r)


if __name__ == "__main__":
    main()
