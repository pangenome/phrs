#!/usr/bin/env python3
"""Lane B round 2, part 1: MAPQ >= 1 selection on the clean-arm exact-window flank universe.

Implements the dialectician round-2 order for Lane B:
  * run the existing thinning analysis at MAPQ >= 1, within margin >= 3, and separately on each
    complement, keeping the same retained counts and original contact weights;
  * report occupancy (non-empty arm pairs / coverage) versus positive-cell correlation alongside
    the full-matrix Mantel rho, so that the change in association can be decomposed;
  * report the four joint MAPQ (>=1 vs 0) x margin (>=3 vs <3) strata.

Clean arms (armset 3) are the primary object; all arms (armset 0) are included for continuity with
round 1. Each null draws n = actual retained contact count pairs without replacement from the
named parent pre-filter universe, keeping each contact's original `val` weight and the original
normalisation. Deterministic seeds:
  thinning: 20270101 + 1000*genome_index + 100*armset + 10*step_index + parent_index
  bootstrap: 20270102 + 1000*genome_index + 100*armset + step_index

Outputs (reconciliation/lanes/B/tables/):
  r2_mapq1_thinning.tsv   actual vs thinning null for every step/stratum (full rho, nonzero rho,
                          occupancy, coverage, empty arm pairs, null intervals, tails, z)
  r2_joint_strata.tsv     the four joint MAPQ/margin strata (counts, occupancy, full/nonzero rho,
                          total weight) on the readable/edits<=10/no-overlap/no-copy base
  r2_mapq0_margin_crosstab.tsv  MAPQ group x margin bin counts / weights (exact clean window)
  r2_mapq0_diagnostics.tsv      MAPQ group diagnostics incl. places-table margin and pl_mq
"""
import csv, os, sys, time
import numpy as np
from scipy.stats import rankdata, spearmanr, norm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from laneB_lib import GenomeData

OUTDIR = "/home/erikg/phrs/reconciliation/lanes/B/tables"
GENOMES = ("CHM13", "HG002")
ARMSETS = (0, 3)
NREP = {3: 5000, 0: 2000}
NBOOT = {3: 500, 0: 200}
SEED_THIN = 20270101
SEED_BOOT = 20270102


def fast_rho(sim_z, c):
    if np.std(c) == 0:
        return np.nan
    rc = rankdata(c)
    rc = (rc - rc.mean()) / rc.std()
    return float((sim_z * rc).mean())


def fast_rho_nonzero(s, c):
    m = c > 0
    if m.sum() < 3:
        return np.nan
    ssm, csm = s[m], c[m]
    if np.std(ssm) == 0 or np.std(csm) == 0:
        return np.nan
    rs = rankdata(ssm)
    rc = rankdata(csm)
    rs = (rs - rs.mean()) / rs.std()
    rc = (rc - rc.mean()) / rc.std()
    return float((rs * rc).mean())


def run_thinning(A, univ_idx, n, sim_z, s_raw, rng, nrep):
    N = len(univ_idx)
    if n < 0 or n > N:
        raise ValueError(f"n={n} outside universe size {N}")
    if n == N or n == 0:
        return None
    a1, a2, val = A["a1"], A["a2"], A["val"]
    II, JJ = A["II"], A["JJ"]
    nA = A["nA"]
    rhos = np.empty(nrep)
    rho_nz = np.empty(nrep)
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
        rho_nz[t] = fast_rho_nonzero(s_raw, c)
        nonzeros[t] = int((c > 0).sum())
        empties[t] = int((c == 0).sum())
        vals_sum[t] = float(v.sum())
    return rhos, rho_nz, empties, nonzeros, vals_sum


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


THIN_HDR = ["genome", "res", "armset", "step", "parent_universe", "n_retained", "n_parent",
            "n_arm_pairs", "total_val_actual", "rho_actual", "rho_actual_nonzero",
            "n_nonzero_actual", "n_empty_actual", "coverage_actual", "boot_lo", "boot_hi",
            "fisher_lo", "fisher_hi", "null_nrep", "rho_null_mean", "rho_null_sd",
            "rho_null_q025", "rho_null_q975", "frac_null_ge_actual", "frac_null_le_actual",
            "z_actual_vs_null", "rho_nonzero_null_mean", "rho_nonzero_null_sd",
            "rho_nonzero_null_q025", "rho_nonzero_null_q975", "empty_null_mean",
            "coverage_null_mean", "nonzero_null_mean", "total_val_null_mean"]


def gather_rows(d, A):
    ex = d.m_in & A["karm"] & d.wfin
    base = ex & d.RD & (d.m_ed <= 10) & ~d.m_ov & ~d.m_cp
    mdef = base & (d.m_mg >= 0)
    mq1 = d.m_mq >= 1
    mq0 = d.m_mq == 0
    mg3 = d.m_mg >= 3
    mg02 = (d.m_mg >= 0) & (d.m_mg < 3)
    universes = {
        "exact_all": ex,
        "base": base,
        "mdef": mdef,
        "margin_ge3": ex & mg3,
        "margin_lt3_mdef": mdef & mg02,
    }
    steps = [
        ("exact_all", ex, None),
        ("mapq_ge1", ex & mq1, "exact_all"),
        ("mapq_eq0", ex & mq0, "exact_all"),
        ("base", base, "exact_all"),
        ("base_mapq_ge1", base & mq1, "base"),
        ("base_mapq_eq0", base & mq0, "base"),
        ("base_mapq_ge1_on_exact", base & mq1, "exact_all"),
        ("base_mapq_eq0_on_exact", base & mq0, "exact_all"),
        ("margin_ge3", ex & mg3, "exact_all"),
        ("margin_ge3_mapq_ge1", ex & mg3 & mq1, "margin_ge3"),
        ("margin_ge3_mapq_eq0", ex & mg3 & mq0, "margin_ge3"),
        ("margin_ge3_mapq_ge1_on_exact", ex & mg3 & mq1, "exact_all"),
        ("margin_ge3_mapq_eq0_on_exact", ex & mg3 & mq0, "exact_all"),
        ("margin_lt3_mapq_ge1", mdef & mg02 & mq1, "margin_lt3_mdef"),
        ("margin_lt3_mapq_eq0", mdef & mg02 & mq0, "margin_lt3_mdef"),
        ("joint_mapq_ge1_margin_ge3", mdef & mq1 & mg3, "mdef"),
        ("joint_mapq_ge1_margin_lt3", mdef & mq1 & mg02, "mdef"),
        ("joint_mapq_eq0_margin_ge3", mdef & mq0 & mg3, "mdef"),
        ("joint_mapq_eq0_margin_lt3", mdef & mq0 & mg02, "mdef"),
    ]
    return steps, universes


def main():
    t0 = time.time()
    thin_rows = []
    joint_rows = []
    crosstab_rows = []
    diag_rows = []
    for gi, G in enumerate(GENOMES):
        d = GenomeData(G, 50000)
        for armset in ARMSETS:
            A = d.arm_setup(armset)
            nA = A["nA"]
            chroms = np.array([a.rsplit("_", 1)[0] for a in A["arms"]])
            s_raw = A["sim_pairs"]
            rs = rankdata(s_raw)
            sim_z = (rs - rs.mean()) / rs.std()
            steps, universes = gather_rows(d, A)
            univ_idx = {k: np.nonzero(v & A["karm"] & d.wfin)[0] for k, v in universes.items()}
            nrep = NREP[armset]
            nboot = NBOOT[armset]
            for si, (name, mask, parent) in enumerate(steps):
                sel_mask = mask & A["karm"] & d.wfin
                n_ret = int(sel_mask.sum())
                M = d.make_matrix(A, mask)
                c = M[A["II"], A["JJ"]]
                rho_act = d.rho_matrix(A, M)
                rho_act_nz = fast_rho_nonzero(s_raw, c)
                n_empty = int((c == 0).sum())
                total_val = float(A["val"][np.nonzero(sel_mask)[0]].sum())
                rng_b = np.random.default_rng(SEED_BOOT + 1000 * gi + 100 * armset + si)
                blo, bhi, _ = boot_ci(A, M, chroms, rng_b, nboot)
                zf = np.arctanh(rho_act) if np.isfinite(rho_act) and abs(rho_act) < 1 else np.nan
                se = 1 / np.sqrt(nA - 3)
                flo, fhi = np.tanh(zf - norm.ppf(.975) * se), np.tanh(zf + norm.ppf(.975) * se)
                row = dict(genome=G, res=50000, armset=armset, step=name,
                           parent_universe=parent or "-", n_retained=n_ret,
                           n_parent=(len(univ_idx[parent]) if parent else n_ret),
                           n_arm_pairs=len(A["pairs"]), total_val_actual=total_val,
                           rho_actual=rho_act, rho_actual_nonzero=rho_act_nz,
                           n_nonzero_actual=int((c > 0).sum()), n_empty_actual=n_empty,
                           coverage_actual=1 - n_empty / len(A["pairs"]),
                           boot_lo=blo, boot_hi=bhi, fisher_lo=flo, fisher_hi=fhi,
                           null_nrep=0, rho_null_mean=np.nan, rho_null_sd=np.nan,
                           rho_null_q025=np.nan, rho_null_q975=np.nan,
                           frac_null_ge_actual=np.nan, frac_null_le_actual=np.nan,
                           z_actual_vs_null=np.nan, rho_nonzero_null_mean=np.nan,
                           rho_nonzero_null_sd=np.nan, rho_nonzero_null_q025=np.nan,
                           rho_nonzero_null_q975=np.nan, empty_null_mean=np.nan,
                           coverage_null_mean=np.nan, nonzero_null_mean=np.nan,
                           total_val_null_mean=np.nan)
                if parent is not None and n_ret > 0 and n_ret < len(univ_idx[parent]):
                    rng = np.random.default_rng(SEED_THIN + 1000 * gi + 100 * armset +
                                                10 * si + list(universes).index(parent))
                    res = run_thinning(A, univ_idx[parent], n_ret, sim_z, s_raw, rng, nrep)
                    rhos, rnz, empties, nonzeros, vals_sum = res
                    fin = np.isfinite(rhos)
                    r = rhos[fin]
                    mean, sd = float(r.mean()), float(r.std(ddof=1))
                    rnzf = rnz[np.isfinite(rnz)]
                    row.update(
                        null_nrep=int(r.size), rho_null_mean=mean, rho_null_sd=sd,
                        rho_null_q025=float(np.percentile(r, 2.5)),
                        rho_null_q975=float(np.percentile(r, 97.5)),
                        frac_null_ge_actual=float(np.mean(r >= rho_act)),
                        frac_null_le_actual=float(np.mean(r <= rho_act)),
                        z_actual_vs_null=float((rho_act - mean) / sd) if sd > 0 else np.nan,
                        rho_nonzero_null_mean=(float(rnzf.mean()) if rnzf.size else np.nan),
                        rho_nonzero_null_sd=(float(rnzf.std(ddof=1)) if rnzf.size > 1 else np.nan),
                        rho_nonzero_null_q025=(float(np.percentile(rnzf, 2.5)) if rnzf.size else np.nan),
                        rho_nonzero_null_q975=(float(np.percentile(rnzf, 97.5)) if rnzf.size else np.nan),
                        empty_null_mean=float(empties.mean()),
                        coverage_null_mean=float((1 - empties / len(A["pairs"])).mean()),
                        nonzero_null_mean=float(nonzeros.mean()),
                        total_val_null_mean=float(vals_sum.mean()))
                thin_rows.append(row)
                print(f"{G} a{armset} {name:32s} parent={str(parent):15s} n={n_ret:5d}/{row['n_parent']:5d} "
                      f"rho={rho_act:7.4f} nz={rho_act_nz:7.4f} nonempty={row['n_nonzero_actual']:3d} "
                      f"null={row['rho_null_mean']:7.4f}±{row['rho_null_sd']:.4f} "
                      f"p_ge={row['frac_null_ge_actual']:.3f}", flush=True)
            # joint strata table on the readable base (explicit 2x2 on margin-defined base,
            # plus the missing-margin rows on the full readable base)
            exact_u = d.m_in & A["karm"] & d.wfin
            base_u = exact_u & d.RD & (d.m_ed <= 10) & ~d.m_ov & ~d.m_cp
            mdef_u = base_u & (d.m_mg >= 0)
            for univ_label, umask, mg_defs in (
                    ("margin_defined_base", mdef_u,
                     (("margin_ge3", d.m_mg >= 3), ("margin_0_2", (d.m_mg >= 0) & (d.m_mg < 3)))),
                    ("readable_ed10_noov_nocopy_base", base_u,
                     (("margin_ge3", d.m_mg >= 3),
                      ("margin_0_2", (d.m_mg >= 0) & (d.m_mg < 3)),
                      ("margin_missing", d.m_mg < 0)))):
                for mql, mq in (("mapq_ge1", d.m_mq >= 1), ("mapq_eq0", d.m_mq == 0)):
                    for mgl, mg in mg_defs:
                        mm = umask & mq & mg
                        n = int(mm.sum())
                        if n == 0:
                            continue
                        M = d.make_matrix(A, mm)
                        c = M[A["II"], A["JJ"]]
                        joint_rows.append(dict(
                            genome=G, armset=armset, universe=univ_label,
                            mapq_stratum=mql, margin_stratum=mgl, n_retained=n,
                            total_val=float(A["val"][np.nonzero(mm)[0]].sum()),
                            n_nonzero=int((c > 0).sum()),
                            coverage=float((c > 0).mean()),
                            rho_full=d.rho_matrix(A, M),
                            rho_nonzero=fast_rho_nonzero(s_raw, c)))
            # MAPQ x margin crosstab and diagnostics on exact clean/all-window universe
            for uname, umask in (("exact_window", exact_u),):
                for mql, mq in (("0", d.m_mq == 0), ("1", d.m_mq == 1), (">=2", d.m_mq >= 2)):
                    for mgl, mg in (("missing", d.m_mg < 0), ("0", d.m_mg == 0), ("1", d.m_mg == 1),
                                    ("2", d.m_mg == 2), ("3-8", (d.m_mg >= 3) & (d.m_mg <= 8)),
                                    ("9", d.m_mg == 9)):
                        mm = umask & mq & mg
                        if int(mm.sum()) == 0:
                            continue
                        crosstab_rows.append(dict(
                            genome=G, armset=armset, universe=uname, mapq_group=mql,
                            margin_bin=mgl, n=int(mm.sum()),
                            total_val=float(A["val"][np.nonzero(mm)[0]].sum())))
                    mm = umask & mq
                    if int(mm.sum()) == 0:
                        continue
                    mgd = d.m_mg[mm & (d.m_mg >= 0)]
                    plq = d.pl_mq[mm]
                    # haplotype suffix agreement (HG002 has _MATERNAL/_PATERNAL labels)
                    ep = [(a.find("_MATERNAL") >= 0, b.find("_MATERNAL") >= 0)
                          for a, b in zip(np.array(d.e1)[np.nonzero(mm)[0]],
                                          np.array(d.e2)[np.nonzero(mm)[0]])]
                    same_hap = float(np.mean([x == y for x, y in ep])) if ep else np.nan
                    diag_rows.append(dict(
                        genome=G, armset=armset, universe=uname, mapq_group=mql,
                        n=int(mm.sum()),
                        median_margin_defined=(float(np.median(mgd)) if mgd.size else np.nan),
                        frac_margin_missing=float(np.mean(d.m_mg[mm] < 0)),
                        frac_margin_ge3=float(np.mean(d.m_mg[mm] >= 3)),
                        frac_other_eq0=float(np.mean(d.m_mg[mm] == 0)),
                        frac_other_eq9=float(np.mean(d.m_mg[mm] == 9)),
                        median_pl_mq=(float(np.median(plq)) if plq.size else np.nan),
                        frac_pl_mq_ge2=float(np.mean(plq >= 2)),
                        frac_edits_le10=float(np.mean(d.m_ed[mm] <= 10)),
                        frac_same_haplotype_suffix=same_hap))
            print(f"# {G} a{armset} done", flush=True)

    def write(path, hdr, rows):
        with open(path, "w") as f:
            w = csv.DictWriter(f, fieldnames=hdr, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in rows:
                out = {}
                for k in hdr:
                    v = r.get(k, np.nan)
                    if isinstance(v, float):
                        out[k] = f"{v:.6g}" if np.isfinite(v) else "nan"
                    else:
                        out[k] = v
                w.writerow(out)

    write(f"{OUTDIR}/r2_mapq1_thinning.tsv", THIN_HDR, thin_rows)
    write(f"{OUTDIR}/r2_joint_strata.tsv",
          ["genome", "armset", "universe", "mapq_stratum", "margin_stratum", "n_retained",
           "total_val", "n_nonzero", "coverage", "rho_full", "rho_nonzero"], joint_rows)
    write(f"{OUTDIR}/r2_mapq0_margin_crosstab.tsv",
          ["genome", "armset", "universe", "mapq_group", "margin_bin", "n", "total_val"],
          crosstab_rows)
    write(f"{OUTDIR}/r2_mapq0_diagnostics.tsv",
          ["genome", "armset", "universe", "mapq_group", "n", "median_margin_defined",
           "frac_margin_missing", "frac_margin_ge3", "frac_other_eq0", "frac_other_eq9",
           "median_pl_mq", "frac_pl_mq_ge2", "frac_edits_le10", "frac_same_haplotype_suffix"],
          diag_rows)
    print(f"wrote r2 flank tables in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
