#!/usr/bin/env python3
"""Lane B: compare every flank-bridge filter step with random thinning of the pre-filter contact
universe at the same retained count.

Outputs:
  tables/thinning_vs_filter.tsv   (main table: actual vs thinning null for rho, empty pairs, coverage)
  tables/actual_steps_summary.tsv (effect magnitude, bootstrap uncertainty, coverage for actual steps)
Deterministic seeds: seed = 20261231 + 1000*genome_index + 100*armset + step_index (thinning),
20261232 + 1000*genome_index + 100*armset + step_index (bootstrap).
5000 thinning draws; 2000 arm-bootstrap draws.
"""
import csv, os, sys, time
import numpy as np
from scipy.stats import rankdata, spearmanr, norm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from laneB_lib import GenomeData, matrix_from_indices, rank_z

OUTDIR = "/home/erikg/phrs/reconciliation/lanes/B/tables"
NREP = 5000
NBOOT = 2000
SEED_THIN = 20261231
SEED_BOOT = 20261232
GENOMES = ("CHM13", "HG002")
ARMSETS = (0, 3)


def fast_rho(sim_z, c):
    if np.std(c) == 0:
        return np.nan
    rc = rankdata(c)
    rc = (rc - rc.mean()) / rc.std()
    return float((sim_z * rc).mean())


def run_thinning(A, univ_idx, n, sim_z, rng, nrep):
    """Draw n pairs without replacement from univ_idx; return null arrays."""
    N = len(univ_idx)
    if n < 0 or n > N:
        raise ValueError(f"n={n} outside universe size {N}")
    if n == N:
        return None
    a1, a2, val = A["a1"], A["a2"], A["val"]
    II, JJ = A["II"], A["JJ"]
    nA = A["nA"]
    rhos = np.empty(nrep)
    empties = np.empty(nrep, int)
    nonzeros = np.empty(nrep, int)
    vals_sum = np.empty(nrep)
    for t in range(nrep):
        pick = rng.choice(N, n, replace=False)
        idx = univ_idx[pick]
        v = val[idx]
        M = np.zeros((nA, nA), float)
        np.add.at(M, (a1[idx], a2[idx]), v)
        np.add.at(M, (a2[idx], a1[idx]), v)
        c = M[II, JJ]
        rhos[t] = fast_rho(sim_z, c)
        empties[t] = int((c == 0).sum())
        nonzeros[t] = int((c > 0).sum())
        vals_sum[t] = float(v.sum())
    return rhos, empties, nonzeros, vals_sum


def boot_ci(A, M, chroms, rng, nboot):
    S = A["S"]
    nA = A["nA"]
    iu, ju = np.triu_indices(nA, 1)
    out = np.empty(nboot)
    for t in range(nboot):
        idx = rng.integers(0, nA, nA)
        sb = S[np.ix_(idx, idx)]
        cb = M[np.ix_(idx, idx)]
        m = (chroms[idx][iu] != chroms[idx][ju]) & ~np.isnan(sb[iu, ju])
        if m.sum() < 3:
            out[t] = np.nan
        else:
            out[t] = spearmanr(sb[iu, ju][m], cb[iu, ju][m])[0]
    return float(np.nanpercentile(out, 2.5)), float(np.nanpercentile(out, 97.5)), float(np.nanstd(out, ddof=1))


def summarize_null(name, rho_act, A, rhos, empties, nonzeros, vals_sum, n_pairs, nrep, n_ret, n_univ,
                   rho_act_nz, n_empty_act, n_zero_act, total_val_act):
    d = {}
    d.update(genome=name[0], res=name[1], armset=name[2], step=name[3], universe=name[4],
             n_retained=n_ret, n_universe=n_univ, n_arm_pairs=n_pairs,
             rho_actual=rho_act, rho_actual_nonzero=rho_act_nz,
             n_nonzero_actual=int(n_pairs - n_empty_act), n_empty_actual=int(n_empty_act),
             coverage_actual=(1 - n_empty_act / n_pairs), total_val_actual=total_val_act)
    if rho_act is None or not np.isfinite(rho_act) or nrep == 0 or rhos is None:
        d.update(null_nrep=0, rho_null_mean=np.nan, rho_null_sd=np.nan, rho_null_q025=np.nan,
                 rho_null_q975=np.nan, rho_null_min=np.nan, rho_null_max=np.nan,
                 frac_null_ge_actual=np.nan, frac_null_le_actual=np.nan, z_actual_vs_null=np.nan,
                 empty_null_mean=np.nan, empty_null_q025=np.nan, empty_null_q975=np.nan,
                 coverage_null_mean=np.nan, coverage_null_q025=np.nan, coverage_null_q975=np.nan,
                 nonzero_null_mean=np.nan, total_val_null_mean=np.nan)
        return d
    finite = np.isfinite(rhos)
    r = rhos[finite]
    mean, sd = float(r.mean()), float(r.std(ddof=1))
    d.update(null_nrep=int(r.size), rho_null_mean=mean, rho_null_sd=sd,
             rho_null_q025=float(np.percentile(r, 2.5)), rho_null_q975=float(np.percentile(r, 97.5)),
             rho_null_min=float(r.min()), rho_null_max=float(r.max()),
             frac_null_ge_actual=float(np.mean(r >= rho_act)),
             frac_null_le_actual=float(np.mean(r <= rho_act)),
             z_actual_vs_null=float((rho_act - mean) / sd) if sd > 0 else np.nan,
             empty_null_mean=float(empties.mean()), empty_null_q025=float(np.percentile(empties, 2.5)),
             empty_null_q975=float(np.percentile(empties, 97.5)),
             coverage_null_mean=float((1 - empties / n_pairs).mean()),
             coverage_null_q025=float(np.percentile(1 - empties / n_pairs, 2.5)),
             coverage_null_q975=float(np.percentile(1 - empties / n_pairs, 97.5)),
             nonzero_null_mean=float(nonzeros.mean()),
             total_val_null_mean=float(vals_sum.mean()))
    return d


THIN_HDR = ["genome", "res", "armset", "step", "universe", "n_retained", "n_universe", "n_arm_pairs",
            "rho_actual", "rho_actual_nonzero", "n_nonzero_actual", "n_empty_actual", "coverage_actual",
            "total_val_actual", "null_nrep", "rho_null_mean", "rho_null_sd", "rho_null_q025", "rho_null_q975",
            "rho_null_min", "rho_null_max", "frac_null_ge_actual", "frac_null_le_actual", "z_actual_vs_null",
            "empty_null_mean", "empty_null_q025", "empty_null_q975", "coverage_null_mean",
            "coverage_null_q025", "coverage_null_q975", "nonzero_null_mean", "total_val_null_mean"]


def main():
    t0 = time.time()
    thin_rows = []
    act_rows = []
    for gi, G in enumerate(GENOMES):
        d = GenomeData(G, 50000)
        for armset in ARMSETS:
            A = d.arm_setup(armset)
            nA = A["nA"]
            chroms = np.array([a.rsplit("_", 1)[0] for a in A["arms"]])
            s = A["sim_pairs"]
            rs = rankdata(s)
            sim_z = (rs - rs.mean()) / rs.std()
            univ_exact = np.nonzero(d.m_in & A["karm"] & d.wfin)[0]
            univ_pub = np.nonzero(A["karm"] & d.wfin)[0]
            step_dict = dict(d.steps_all)
            # actual summary + thinning for each step
            for si, (name, mask) in enumerate(d.steps_all):
                sel_mask = mask & A["karm"] & d.wfin
                n_ret = int(sel_mask.sum())
                M = d.make_matrix(A, mask)
                c = M[A["II"], A["JJ"]]
                rho_act = d.rho_matrix(A, M)
                nz = c > 0
                rho_act_nz = float(spearmanr(s[nz], c[nz])[0]) if nz.sum() >= 3 else np.nan
                n_empty = int((c == 0).sum())
                total_val = float(A["val"][np.nonzero(sel_mask)[0]].sum())
                # bootstrap CI of the actual filter (own seed)
                rng_b = np.random.default_rng(SEED_BOOT + 1000 * gi + 100 * armset + si)
                blo, bhi, bsd = boot_ci(A, M, chroms, rng_b, NBOOT)
                # Fisher z CI
                z = np.arctanh(rho_act)
                se = 1 / np.sqrt(nA - 3)
                flo, fhi = np.tanh(z - norm.ppf(.975) * se), np.tanh(z + norm.ppf(.975) * se)
                act_rows.append(dict(genome=G, res=50000, armset=armset, step=name,
                                     n_retained=n_ret, n_arm_pairs=len(A["pairs"]),
                                     rho=rho_act, boot_lo=blo, boot_hi=bhi, boot_sd=bsd,
                                     fisher_lo=flo, fisher_hi=fhi, n_empty=n_empty,
                                     coverage=1 - n_empty / len(A["pairs"]),
                                     n_nonzero=int(nz.sum()), rho_nonzero=rho_act_nz,
                                     total_val=total_val))
                # thinning universe
                if name == "pub_bins_all":
                    univ = univ_pub
                    univ_name = "pub_bins"
                else:
                    univ = univ_exact
                    univ_name = "exact_window"
                rng = np.random.default_rng(SEED_THIN + 1000 * gi + 100 * armset + si)
                nrep = NREP
                res = run_thinning(A, univ, n_ret, sim_z, rng, nrep)
                if res is None:
                    rhos = None
                    nrep_eff = 0
                    empties = nonzeros = vals_sum = None
                else:
                    rhos, empties, nonzeros, vals_sum = res
                    nrep_eff = nrep
                row = summarize_null((G, 50000, armset, name, univ_name), rho_act, A,
                                     rhos, empties, nonzeros, vals_sum, len(A["pairs"]), nrep_eff,
                                     n_ret, len(univ), rho_act_nz, n_empty, None, total_val)
                thin_rows.append(row)
                print(f"{G} a{armset} {name:24s} n={n_ret:5d}/{len(univ):5d} rho={rho_act:7.4f} "
                      f"null={row['rho_null_mean']:7.4f}±{row['rho_null_sd']:.4f} "
                      f"p_ge={row['frac_null_ge_actual']:.3f}", flush=True)
            # transition pub_bins -> exact window on this arm set
            ex_name = "ex_all"
            ex_mask = step_dict["ex_all"]
            sel_ex = ex_mask & A["karm"] & d.wfin
            n_ex = int(sel_ex.sum())
            M_ex = d.make_matrix(A, ex_mask)
            c_ex = M_ex[A["II"], A["JJ"]]
            rho_ex = d.rho_matrix(A, M_ex)
            nz_ex = c_ex > 0
            rho_ex_nz = float(spearmanr(s[nz_ex], c_ex[nz_ex])[0]) if nz_ex.sum() >= 3 else np.nan
            rng = np.random.default_rng(SEED_THIN + 1000 * gi + 100 * armset + 99)
            res = run_thinning(A, univ_pub, n_ex, sim_z, rng, NREP)
            rhos, empties, nonzeros, vals_sum = res
            row = summarize_null((G, 50000, armset, "pub_bins_to_exact", "pub_bins"), rho_ex, A,
                                 rhos, empties, nonzeros, vals_sum, len(A["pairs"]), NREP,
                                 n_ex, len(univ_pub), rho_ex_nz, int((c_ex == 0).sum()), None,
                                 float(A["val"][np.nonzero(sel_ex)[0]].sum()))
            thin_rows.append(row)
            print(f"{G} a{armset} {'pub_bins_to_exact':24s} n={n_ex:5d}/{len(univ_pub):5d} rho={rho_ex:7.4f} "
                  f"null={row['rho_null_mean']:7.4f}±{row['rho_null_sd']:.4f} "
                  f"p_ge={row['frac_null_ge_actual']:.3f}", flush=True)
    os.makedirs(OUTDIR, exist_ok=True)
    with open(f"{OUTDIR}/thinning_vs_filter.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=THIN_HDR, delimiter="\t")
        w.writeheader()
        for r in thin_rows:
            out = {}
            for k in THIN_HDR:
                v = r.get(k, np.nan)
                if isinstance(v, float):
                    out[k] = f"{v:.6g}" if np.isfinite(v) else "nan"
                else:
                    out[k] = v
            w.writerow(out)
    AHDR = ["genome", "res", "armset", "step", "n_retained", "n_arm_pairs", "rho", "boot_lo", "boot_hi",
            "boot_sd", "fisher_lo", "fisher_hi", "n_empty", "coverage", "n_nonzero", "rho_nonzero",
            "total_val"]
    with open(f"{OUTDIR}/actual_steps_summary.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=AHDR, delimiter="\t")
        w.writeheader()
        for r in act_rows:
            out = {}
            for k in AHDR:
                v = r[k]
                if isinstance(v, float):
                    out[k] = f"{v:.6g}" if np.isfinite(v) else "nan"
                else:
                    out[k] = v
            w.writerow(out)
    print(f"wrote tables in {time.time() - t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
