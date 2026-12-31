#!/usr/bin/env python3
"""Lane A step 1: reproduce the original flank statistic from the stored flank matrices.

Inputs (read-only):
  /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/cascade_flank/flank_{G}_hic_{res}/*_contact_matrix.tsv
  /home/erikg/phrs/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv
  /home/erikg/phrs/data/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv       (213-seed "run" partition)
  /home/erikg/phrs/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv   (754-seed partition)
Outputs:
  tables/original_stats.tsv
Independent implementation (does not import scripts/hic/bw_mantel_pairsets.py).
"""
import collections, csv, glob, itertools, os, sys
import numpy as np
from scipy.stats import spearmanr, mannwhitneyu, rankdata

MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
REPO = "/home/erikg/phrs"
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "tables")
NPERM = 10000
SEED = 20261229
STRIP = ("_MATERNAL", "_PATERNAL", "_HAP1", "_HAP2")


def arm(a):
    for s in STRIP:
        a = a.replace(s, "")
    return a


def chrom(a):
    return a.rsplit("_", 1)[0]


def read_matrix(path):
    rows = list(csv.reader(open(path), delimiter="\t"))
    labs = [r[0] for r in rows[1:]]
    assert rows[0][1:] == labs, path
    M = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
    return labs, M


def collapse(labs, M):
    """Arm level matrix: mean over all ordered haplotype-label combinations."""
    arms = list(dict.fromkeys(arm(a) for a in labs))
    ix = {a: i for i, a in enumerate(arms)}
    A = np.zeros((len(arms), len(arms)))
    N = np.zeros((len(arms), len(arms)), int)
    for i, x in enumerate(labs):
        for j, y in enumerate(labs):
            A[ix[arm(x)], ix[arm(y)]] += M[i, j]
            N[ix[arm(x)], ix[arm(y)]] += 1
    return arms, A / N


def read_dist(path):
    rows = list(csv.reader(open(path), delimiter="\t"))
    cols = [c for c in rows[0] if c]
    D = {(r[0], c): float(v) for r in rows[1:] for c, v in zip(cols, r[1:])}
    return D, [r[0] for r in rows[1:]]


def mantel(C, arms, D, rng, npairs_perm=NPERM):
    n = len(arms)
    pairs = [(i, j) for i, j in itertools.combinations(range(n), 2) if chrom(arms[i]) != chrom(arms[j])
             and (arms[i], arms[j]) in D]
    II = np.array([i for i, j in pairs]); JJ = np.array([j for i, j in pairs])
    S = np.array([[1.0 - D.get((a, b), np.nan) for b in arms] for a in arms])
    s = S[II, JJ]; c = C[II, JJ]
    rho = spearmanr(s, c)[0]
    rc = rankdata(c); rc = (rc - rc.mean()) / rc.std()
    null = np.empty(npairs_perm)
    for k in range(npairs_perm):
        p = rng.permutation(n)
        x = S[np.ix_(p, p)][II, JJ]
        rs = rankdata(x); null[k] = ((rs - rs.mean()) / rs.std() * rc).mean()
    p_perm = (1 + (null >= rho - 1e-12 * abs(rho)).sum()) / (1 + npairs_perm)
    return dict(n_pairs=len(pairs), rho=rho, p_perm=p_perm, n_empty=int((c == 0).sum()),
                n_arms_no_contact=int(sum(1 for i in range(n) if C[i].sum() == 0)))


def bw_test(labs, M, arm2comm, inter):
    """B/W at the haplotype-label level: pairs of distinct labels, optionally only different chromosomes."""
    h_base = [arm(x) for x in labs]
    h_chr = [chrom(x) for x in h_base]
    h_com = [arm2comm.get(x) for x in h_base]
    w, b = [], []
    n_drop = 0
    for i, j in itertools.combinations(range(len(labs)), 2):
        if inter and h_chr[i] == h_chr[j]:
            n_drop += 1
            continue
        ci, cj = h_com[i], h_com[j]
        (w if ci is not None and cj is not None and ci == cj else b).append(M[i, j])
    w = np.array(w); b = np.array(b)
    U, p = mannwhitneyu(w, b, alternative="greater")
    return dict(within_mean=w.mean(), between_mean=b.mean(), BW=b.mean() / w.mean(),
                n_within=len(w), n_between=len(b), n_dropped_same_chrom=n_drop, U=U, p=p)


def main():
    D, Dall = read_dist(f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv")
    # run partition (213-seed, arm names *_parm/*_qarm)
    comm_run = {}
    for r in csv.DictReader(open(f"{REPO}/data/hprcv2.1Mb.subtelo.arm-leiden.communities.tsv"), delimiter="\t"):
        a = r["arm"].replace("_parm", "_p").replace("_qarm", "_q")
        comm_run[a] = r["community"]
    comm_754 = {r["ChromArm"]: r["Community"] for r in
                csv.DictReader(open(f"{REPO}/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"), delimiter="\t")}
    # stored cross-check tables
    stored_bw = {}
    for r in csv.DictReader(open(f"{REPO}/scripts/hic/bw_mantel_pairsets.tsv"), delimiter="\t"):
        stored_bw[(r["run"], r["statistic"], r["partition"], r["pairs"])] = r

    rows = []
    for G in ("CHM13", "HG002"):
        for res in (50000, 20000, 10000):
            d = f"{MOOSE}/pggb_final33/cascade_flank/flank_{G}_hic_{res}"
            mf = glob.glob(d + "/*_contact_matrix.tsv")
            gf = glob.glob(d + "/*_global_test.tsv")
            assert len(mf) == 1 and len(gf) == 1, d
            labs, M = read_matrix(mf[0])
            gt = {r["test"]: r for r in csv.DictReader(open(gf[0]), delimiter="\t")}
            arms, C = collapse(labs, M)
            C = (C + C.T) / 2
            keep = [a for a in arms if a in set(Dall)]
            k = [arms.index(a) for a in keep]
            C = C[np.ix_(k, k)]
            rng = np.random.default_rng(SEED)
            m = mantel(C, keep, D, rng)
            rng_all = np.random.default_rng(SEED)
            # all-pairs Mantel (including same chromosome) for the global_test cross-check
            n = len(keep)
            S = np.array([[1.0 - D[(a, b)] for b in keep] for a in keep])
            iu, ju = np.triu_indices(n, 1)
            rho_all = spearmanr(S[iu, ju], C[iu, ju])[0]
            bwr_all = bw_test(labs, M, comm_run, inter=False)
            bwr_int = bw_test(labs, M, comm_run, inter=True)
            b754_all = bw_test(labs, M, comm_754, inter=False)
            b754_int = bw_test(labs, M, comm_754, inter=True)
            krun = f"flank_{G}_hic_{res}"
            sb = {}
            for pairs in ("all", "inter"):
                r = stored_bw[(krun, "mantel", "NA", pairs)]
                sb[f"stored_mantel_{pairs}"] = float(r["rho"])
            for tag, pars, vals in (("run", "all", bwr_all), ("run", "inter", bwr_int),
                                    ("freq754", "all", b754_all), ("freq754", "inter", b754_int)):
                r = stored_bw[(krun, "BW", tag, pars)]
                sb[f"stored_BW_{tag}_{pars}"] = float(r["BW"])
            row = dict(genome=G, res=res, n_hap_labels=len(labs), n_arms=len(keep), n_pairs=m["n_pairs"],
                       rho_inter=round(m["rho"], 8), p_perm_inter=m["p_perm"],
                       rho_all=round(rho_all, 8), n_empty_pairs_inter=m["n_empty"],
                       n_arms_no_contact=m["n_arms_no_contact"],
                       BW_run_all=bwr_all["BW"], BW_run_inter=bwr_int["BW"],
                       BW_754_all=b754_all["BW"], BW_754_inter=b754_int["BW"],
                       U_run_all=bwr_all["U"], p_run_all=bwr_all["p"],
                       U_run_inter=bwr_int["U"], p_run_inter=bwr_int["p"],
                       global_test_mantel_all=float(gt["mantel"]["U_statistic"]),
                       global_test_within=float(gt["within_vs_between"]["within_mean"]),
                       global_test_between=float(gt["within_vs_between"]["between_mean"]),
                       **sb)
            rows.append(row)
            print(f"{G} {res}: arms {len(keep)} pairs {m['n_pairs']} rho_inter {m['rho']:.8f} "
                  f"(stored {sb['stored_mantel_inter']:.8f}) rho_all {rho_all:.8f} "
                  f"(global {row['global_test_mantel_all']:.8f}) BW_run_all {bwr_all['BW']:.8g} "
                  f"BW_run_inter {bwr_int['BW']:.8g} BW_754_inter {b754_int['BW']:.8g}", flush=True)
    hdr = list(rows[0].keys())
    with open(f"{OUT}/original_stats.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in hdr) + "\n")
    print("wrote", f"{OUT}/original_stats.tsv")


if __name__ == "__main__":
    main()
