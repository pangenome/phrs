#!/usr/bin/env python3
"""Lane B round 2, part 3: matched-loss thinning of the PHR contact selection (UNIQUE = 1, 3).

The four PHR maps are fitted with the published contact_certain_ratio model (extra edits >= 3,
read weights 1/monomer_pairs so each read weighs as one pair, common similarity-class effects,
per-map arm effects, covariates and distance classes). For each stricter selection U:

  molecule_count       draw the same number of whole reads per assay as the actual UNIQUE=U
                       number, from the UNIQUE=0 base read universe, keeping all base contacts of
                       each drawn read with original read weights; exposure T fixed at the actual
                       UNIQUE=U simulated contacts (the published model's exposure);
  molecule_weight      same whole-molecule sampling but stop at the actual retained effective
                       weight (sum of 1/monomer_pairs weights) per assay;
  monomer_pair_weight  comparison: draw individual monomer-pair contact rows independently
                       (ignoring molecule grouping) to the same retained effective weight.

For every null draw the same four-map Poisson model is refitted (warm-started from the actual
UNIQUE=U fit; outer limit 60, tolerance 1e-3 on beta) and the most-similar-quarter / lower-class
ratio exp(b0) is recorded.

Outputs:
  tables/r2_phr_selection_thinning.tsv  actual vs null summaries
  tables/r2_phr_thinning_draws.tsv      every draw (ratio, retained reads/rows/weight)
"""
import copy, csv, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r2_phr_lib import (NAMES, OUTDIR, load_maps, fit_ratio, molecule_groups,
                        sample_whole_molecules_count, sample_whole_molecules_weight,
                        sample_rows_weight)

SEED0 = 20270601
NREP = {
    (1, "molecule_count"): 500,
    (1, "molecule_weight"): 200,
    (1, "monomer_pair_weight"): 200,
    (3, "molecule_count"): 500,
    (3, "molecule_weight"): 200,
    (3, "monomer_pair_weight"): 200,
}
FIT_KW = dict(limit=60, tol=1e-3, strict=False)


def write_tsv(path, hdr, rows):
    with open(path, "w") as f:
        w = csv.DictWriter(f, fieldnames=hdr, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{r[k]:.6g}" if isinstance(r.get(k), float) and np.isfinite(r[k])
                            else ("nan" if isinstance(r.get(k), float) else r.get(k)))
                        for k in hdr})


def main():
    t0 = time.time()
    m0 = load_maps(0)
    structures = [molecule_groups(m) for m in m0]
    summ_rows = []
    draw_rows = []
    for U in (1, 3):
        mt = load_maps(U)
        actual = fit_ratio(mt)
        start = (actual["b"], actual["G"])
        act_ratio = actual["ratio"]
        act_W = sum(float(m.rw.sum()) for m in mt)
        act_rows = sum(len(m.rq) for m in mt)
        act_reads = sum(len(np.unique(m.rid.astype(np.int64))) for m in mt)
        targets = []
        for i, m in enumerate(mt):
            targets.append(dict(n=len(np.unique(m.rid.astype(np.int64))),
                                w=float(m.rw.sum()), rows=len(m.rq)))
        print(f"== U={U} actual ratio {act_ratio:.4f} reads {act_reads} rows {act_rows} W {act_W:.1f}",
              flush=True)
        for si, scheme in enumerate(("molecule_count", "molecule_weight", "monomer_pair_weight")):
            nrep = NREP[(U, scheme)]
            rng = np.random.default_rng(SEED0 + U * 100 + si)
            ratios = np.empty(nrep)
            tw_arr = np.empty(nrep)
            nread_arr = np.empty(nrep, int)
            nrow_arr = np.empty(nrep, int)
            t1 = time.time()
            for rep in range(nrep):
                copies = []
                for i in range(4):
                    m0i = m0[i]
                    mi = mt[i]
                    ur, ridx, w = structures[i]
                    tg = targets[i]
                    if scheme == "molecule_count":
                        sel = sample_whole_molecules_count(rng, ur, ridx, tg["n"])
                    elif scheme == "molecule_weight":
                        sel = sample_whole_molecules_weight(rng, ur, ridx, w, tg["w"])
                    elif scheme == "monomer_pair_weight":
                        sel = sample_rows_weight(rng, m0i.rw, tg["w"])
                    c = copy.copy(mi)
                    c.rq = m0i.rq[sel]
                    c.rk = m0i.rk[sel]
                    c.rx = m0i.rx[sel]
                    c.rid = m0i.rid[sel]
                    c.rw = m0i.rw[sel]
                    copies.append(c)
                r = fit_ratio(copies, start=start, **FIT_KW)
                ratios[rep] = r["ratio"]
                tw_arr[rep] = sum(float(c.rw.sum()) for c in copies)
                nread_arr[rep] = sum(len(np.unique(c.rid.astype(np.int64))) for c in copies)
                nrow_arr[rep] = sum(len(c.rq) for c in copies)
                draw_rows.append(dict(U=U, scheme=scheme, draw=rep,
                                      ratio=ratios[rep], retained_weight=tw_arr[rep],
                                      retained_reads=int(nread_arr[rep]),
                                      retained_rows=int(nrow_arr[rep]),
                                      converged=r["converged"]))
            mean, sd = float(ratios.mean()), float(ratios.std(ddof=1))
            summ_rows.append(dict(
                U=U, scheme=scheme, actual_ratio=act_ratio, null_nrep=nrep,
                null_mean=mean, null_sd=sd,
                null_q025=float(np.percentile(ratios, 2.5)),
                null_q975=float(np.percentile(ratios, 97.5)),
                null_min=float(ratios.min()), null_max=float(ratios.max()),
                frac_null_ge_actual=float(np.mean(ratios >= act_ratio)),
                frac_null_le_actual=float(np.mean(ratios <= act_ratio)),
                z_actual_vs_null=float((act_ratio - mean) / sd) if sd > 0 else np.nan,
                actual_retained_weight=act_W, null_retained_weight_mean=float(tw_arr.mean()),
                actual_retained_reads=act_reads, null_retained_reads_mean=float(nread_arr.mean()),
                actual_retained_rows=act_rows, null_retained_rows_mean=float(nrow_arr.mean()),
                fit_limit=60, fit_tol=1e-3, fit_seconds=time.time() - t1))
            print(f" U={U} {scheme:20s} n={nrep} mean={mean:.3f} sd={sd:.3f} "
                  f"q025={np.percentile(ratios,2.5):.3f} q975={np.percentile(ratios,97.5):.3f} "
                  f"frac_ge_actual={np.mean(ratios>=act_ratio):.3f} "
                  f"frac_le_actual={np.mean(ratios<=act_ratio):.3f} "
                  f"z={(act_ratio-mean)/sd:+.2f} W_null={tw_arr.mean():.1f} ({time.time()-t1:.1f}s)",
                  flush=True)
    write_tsv(f"{OUTDIR}/r2_phr_selection_thinning.tsv",
              ["U", "scheme", "actual_ratio", "null_nrep", "null_mean", "null_sd",
               "null_q025", "null_q975", "null_min", "null_max", "frac_null_ge_actual",
               "frac_null_le_actual", "z_actual_vs_null", "actual_retained_weight",
               "null_retained_weight_mean", "actual_retained_reads", "null_retained_reads_mean",
               "actual_retained_rows", "null_retained_rows_mean", "fit_limit", "fit_tol",
               "fit_seconds"], summ_rows)
    write_tsv(f"{OUTDIR}/r2_phr_thinning_draws.tsv",
              ["U", "scheme", "draw", "ratio", "retained_weight", "retained_reads",
               "retained_rows", "converged"], draw_rows)
    print(f"wrote PHR thinning tables in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
