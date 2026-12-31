#!/usr/bin/env python3
"""Lane D round 2: planted positive and neutral models for the four-map PHR fit.

Runs the contact_certain_ratio.py `known` simulation with our independent
implementation (r2_four_map_fit.draw_known), across the nested UNIQUE filters
(UNIQUE=0/1/3) and arm-exclusion modes (0/1/2), for planted ratio R=1 (neutral)
and R=3 (positive anchored to the observed UNIQUE=0 read-weighted 2.962).
Recomputes medians/quantiles over common seeds, compares with the stored
known0.tsv/known.tsv calibrations and with the observed ratio attenuation.

Outputs:
  tables/r2_known_attenuation.tsv
  tables/r2_planted_vs_observed.tsv
  tables/r2_known_validation.tsv
"""
import collections, csv, os, sys, time
import multiprocessing as mp
import numpy as np
import pandas as pd

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r2_four_map_fit as ff

OUT = "/home/erikg/phrs/reconciliation/lanes/D/tables"
NPROC = 28
MAPS_GL = None
NULL_GL = None
SPEC_GL = None


def _worker(seed):
    r = ff.draw_known(MAPS_GL, NULL_GL, 3, SPEC_GL["mode"], SPEC_GL["R"], SPEC_GL["SD"], seed)
    return (seed, r[0], r[1], r[2])


def run_config(maps, null, mode, R, SD, ndraw=64):
    global MAPS_GL, NULL_GL, SPEC_GL
    MAPS_GL, NULL_GL = maps, null
    SPEC_GL = dict(mode=mode, R=R, SD=SD)
    t0 = time.time()
    ctx = mp.get_context("fork")
    with ctx.Pool(NPROC) as p:
        res = p.map(_worker, list(range(ndraw)), chunksize=1)
    d = pd.DataFrame(res, columns=["seed", "top", "third", "drawn_weight"])
    return d, time.time() - t0


def read_stored_known():
    out = {}
    for fn in ("known.tsv", "known0.tsv"):
        p = f"/home/erikg/phrs/data/audit_sources/contact3d/ratio/{fn}"
        if not os.path.exists(p):
            continue
        for r in csv.reader(open(p), delimiter="\t"):
            maps, t, mode, weight, opt, q, val = r
            if maps != "+".join(ff.MAPS) or t != "3" or weight != "read" or opt != "-":
                continue
            if q.startswith("known_") and q.endswith("_median"):
                parts = q[len("known_"):-len("_median")].split("_")
                R, SD = parts[0], parts[1]
                out[(int(mode), float(R), float(SD))] = float(val)
    return out


def main():
    # 1. validate against stored known0/known medians for UNIQUE=0 (base)
    maps0 = ff.load_maps(ff.MAPS, unique=0, weight="read")
    null0 = ff.null_fit(maps0)
    stored = read_stored_known()
    val_rows = []
    VAL_KEYS = [(0, 1.0, 0.0), (0, 1.5, 0.0), (0, 1.5, 0.3), (2, 1.5, 0.0), (0, 3.0, 0.0)]
    for (mode, R, SD) in VAL_KEYS:
        sv = stored[(mode, R, SD)]
        d, sec = run_config(maps0, null0, mode, R, SD, ndraw=96)
        med = float(np.median(d.top))
        val_rows.append(dict(unique=0, mode=mode, R=R, SD=SD, ndraw=len(d),
                             stored_median=sv, recomputed_median=med,
                             diff=med - sv, sec=round(sec, 1)))
        print("valid", mode, R, SD, "stored", round(sv, 4), "ours", round(med, 4),
              "diff", round(med - sv, 4), f"{sec:.1f}s", flush=True)
    pd.DataFrame(val_rows).to_csv(f"{OUT}/r2_known_validation.tsv", sep="\t", index=False)

    # 2. nested uniqueness / mode attenuation for R=1 (neutral) and R=3 (positive)
    att_rows = []
    for unique in (0, 1, 3):
        maps = ff.load_maps(ff.MAPS, unique=unique, weight="read")
        null = ff.null_fit(maps)
        for R, SD, ndraw in ((1.0, 0.0, 64), (3.0, 0.0, 64), (3.0, 0.3, 48)):
            for mode in (0, 1, 2):
                d, sec = run_config(maps, null, mode, R, SD, ndraw=ndraw)
                rec = dict(unique=unique, mode=mode, R=R, SD=SD, ndraw=len(d),
                           median_top=float(np.median(d.top)),
                           lo_top=float(np.percentile(d.top, 2.5)),
                           hi_top=float(np.percentile(d.top, 97.5)),
                           median_third=float(np.median(d.third)) if R != 1.0 else float(np.median(d.third)),
                           median_drawn_weight=float(np.median(d.drawn_weight)),
                           share_top_gt_1=float(np.mean(d.top > 1.0)),
                           sec=round(sec, 1))
                att_rows.append(rec)
                print("att", rec, flush=True)
    att = pd.DataFrame(att_rows)
    att.to_csv(f"{OUT}/r2_known_attenuation.tsv", sep="\t", index=False)

    # 3. combine observed ratios and stored/our planted medians for comparison
    ratios = pd.read_csv(f"{OUT}/r2_four_map_ratios.tsv", sep="\t")
    obs = ratios[(ratios.weight == "read") & (ratios.reweight == 0) &
                 (ratios.drop_reassigned == 0) & (ratios.kind == "sim")]
    obs_map = {(int(r["unique"]), int(r["mode"])): float(r.sim_ratio) for _, r in obs.iterrows()}
    pv = []
    for _, r in att.iterrows():
        key = (int(r["unique"]), int(r["mode"]))
        obs_v = obs_map.get(key, np.nan)
        pv.append(dict(model="neutral" if r["R"] == 1.0 else "positive", source="recomputed",
                       unique=int(r["unique"]), mode=int(r["mode"]), R=float(r["R"]),
                       SD=float(r["SD"]), planted_median=float(r["median_top"]),
                       planted_lo=float(r["lo_top"]), planted_hi=float(r["hi_top"]),
                       observed=obs_v,
                       ratio_observed_to_planted=float(obs_v / r["median_top"]) if np.isfinite(obs_v) else np.nan))
    # stored UNIQUE=0 medians
    for (mode, R, SD), sv in sorted(stored.items()):
        if SD not in (0.0, 0.3):
            continue
        obs_v = obs_map.get((0, int(mode)), np.nan)
        pv.append(dict(model="neutral" if R == 1.0 else "positive", source="stored_known",
                       unique=0, mode=int(mode), R=float(R), SD=float(SD),
                       planted_median=sv, planted_lo=np.nan, planted_hi=np.nan,
                       observed=obs_v,
                       ratio_observed_to_planted=float(obs_v / sv) if np.isfinite(obs_v) else np.nan))
    pd.DataFrame(pv).to_csv(f"{OUT}/r2_planted_vs_observed.tsv", sep="\t", index=False)
    print("wrote r2_known_attenuation.tsv, r2_planted_vs_observed.tsv, r2_known_validation.tsv", flush=True)


if __name__ == "__main__":
    main()
