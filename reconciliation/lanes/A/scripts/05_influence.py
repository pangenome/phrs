#!/usr/bin/env python3
"""Lane A step 4: leave-one-arm-out influence and haplotype/reference comparison.

Builds (from the same source as 02_bridge.py) the 50 kb arm-level contact matrices for the
published-bin universe, the exact 100 kb window (all arms, clean arms, clean no-XY) and
margin>=3, and reports leave-one-arm-out Mantel rho.  Also compares the haplotype-collapsed
HG002 matrix with maternal-only and paternal-only matrices and with CHM13.
"""
import collections, csv, glob, itertools, os, sys
import numpy as np
from scipy.stats import spearmanr, rankdata

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUTDIR = os.path.join(LANE, "tables")
sys.path.insert(0, HERE)
from importlib import import_module
br = import_module("02_bridge")

MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
REPO = "/home/erikg/phrs"
STRIP = ("_MATERNAL", "_PATERNAL")


def arm(a):
    for s in STRIP:
        a = a.replace(s, "")
    return a


def chrom(a):
    return a.rsplit("_", 1)[0]


def read_matrix(path):
    rows = list(csv.reader(open(path), delimiter="\t"))
    labs = [r[0] for r in rows[1:]]
    assert rows[0][1:] == labs
    return labs, np.array([[float(x) for x in r[1:]] for r in rows[1:]])


def collapse(labs, M, keep_labs=None):
    if keep_labs is not None:
        k = [i for i, x in enumerate(labs) if keep_labs(x)]
        labs = [labs[i] for i in k]
        M = M[np.ix_(k, k)]
    arms = list(dict.fromkeys(arm(a) for a in labs))
    ix = {a: i for i, a in enumerate(arms)}
    A = np.zeros((len(arms), len(arms))); N = np.zeros((len(arms), len(arms)), int)
    for i, x in enumerate(labs):
        for j, y in enumerate(labs):
            A[ix[arm(x)], ix[arm(y)]] += M[i, j]; N[ix[arm(x)], ix[arm(y)]] += 1
    return arms, A / N


def main():
    Drows = list(csv.reader(open(f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"), delimiter="\t"))
    cols = [c for c in Drows[0] if c]
    D = {(r[0], c): float(v) for r in Drows[1:] for c, v in zip(cols, r[1:])}

    # ---- leave-one-arm-out ----
    loo_rows = []
    sum_rows = []
    for G in ("CHM13", "HG002"):
        s = br.Series(G, 50000, nperm=0, nboot=0)
        steps = dict(s.steps())
        states = [("pub_bins_all", 0), ("ex_all", 0), ("ex_margin3", 0),
                  ("pub_bins_all", 3), ("ex_all", 3), ("ex_margin3", 3),
                  ("ex_all", 4), ("ex_margin3", 4)]
        for step, armset in states:
            st = s.prep(armset)
            mask = steps[step]
            C = s.matrix(mask, st)
            c = C[st["II"], st["JJ"]]
            sim = st["sim_pairs"]
            rho = br.spear(sim, c)
            loo = []
            for k, a in enumerate(st["A"]):
                sel = (st["II"] != k) & (st["JJ"] != k)
                r = br.spear(sim[sel], c[sel]) if sel.sum() > 2 else np.nan
                loo.append((a, r, rho - r))
            rr = np.array([x[1] for x in loo])
            top = sorted(loo, key=lambda x: -abs(x[2]))[:6]
            sum_rows.append(dict(genome=G, step=step, armset=armset, n_arms=st["nc"],
                                 n_pairs=len(st["pairs"]), rho=rho,
                                 n_empty_pairs=int((c == 0).sum()),
                                 loo_min=float(np.nanmin(rr)), loo_max=float(np.nanmax(rr)),
                                 loo_sd=float(np.nanstd(rr)),
                                 top_arms=";".join(f"{a}:{r:.4f}:{d:+.4f}" for a, r, d in top)))
            for a, r, d in loo:
                loo_rows.append(dict(genome=G, step=step, armset=armset, arm=a, rho_loo=r, delta=d))
            print(G, step, "set", armset, "rho", round(rho, 6), "n", len(st["pairs"]),
                  "loo", round(float(np.nanmin(rr)), 4), round(float(np.nanmax(rr)), 4),
                  "top", sum_rows[-1]["top_arms"], flush=True)
        # single-copy end arms of HG002, exact window all arms
        if G == "HG002":
            st = s.prep(0)
            C = s.matrix(steps["ex_all"], st)
            cnt = collections.Counter(arm(x) for x in s.labels)
            sing_arms = sorted([a for a, v in cnt.items() if v == 1])
            sel = np.array([not (st["A"][i] in sing_arms or st["A"][j] in sing_arms)
                            for i, j in zip(st["II"], st["JJ"])])
            r0 = br.spear(st["sim_pairs"], C[st["II"], st["JJ"]])
            r1 = br.spear(st["sim_pairs"][sel], C[st["II"], st["JJ"]][sel])
            print("HG002 single-copy arms", sing_arms, "exact-window rho without them", round(r1, 6),
                  "vs all", round(r0, 6), "pairs", int(sel.sum()), "/", len(sel))
            sum_rows.append(dict(genome=G, step="ex_all_no_single_copy_arms", armset=0, n_arms=st["nc"],
                                 n_pairs=int(sel.sum()), rho=r1, n_empty_pairs=-1,
                                 loo_min=np.nan, loo_max=np.nan, loo_sd=np.nan,
                                 top_arms=f"removed_single_copy_arms={','.join(sing_arms)}"))

    with open(f"{OUTDIR}/influence_summary.tsv", "w") as f:
        hdr = ["genome", "step", "armset", "n_arms", "n_pairs", "rho", "n_empty_pairs",
               "loo_min", "loo_max", "loo_sd", "top_arms"]
        f.write("\t".join(hdr) + "\n")
        for r in sum_rows:
            f.write("\t".join(str(r[k]) for k in hdr) + "\n")
    with open(f"{OUTDIR}/influence_loo.tsv", "w") as f:
        hdr = ["genome", "step", "armset", "arm", "rho_loo", "delta"]
        f.write("\t".join(hdr) + "\n")
        for r in loo_rows:
            f.write("\t".join(str(r[k]) for k in hdr) + "\n")

    # ---- haplotype / reference comparison on the original stored 50 kb matrices ----
    hap_rows = []
    mats = {}
    for G in ("CHM13", "HG002"):
        p = glob.glob(f"{MOOSE}/pggb_final33/cascade_flank/flank_{G}_hic_50000/*_contact_matrix.tsv")[0]
        labs, M = read_matrix(p)
        mats[G] = (labs, M)
        arms, C = collapse(labs, M)
        C = (C + C.T) / 2
        pairs = [(i, j) for i, j in itertools.combinations(range(len(arms)), 2) if chrom(arms[i]) != chrom(arms[j])]
        sim = np.array([1.0 - D[(arms[i], arms[j])] for i, j in pairs])
        con = np.array([C[i, j] for i, j in pairs])
        hap_rows.append(dict(genome=G, subset="collapsed", n_hap_labels=len(labs), n_arms=len(arms),
                             n_pairs=len(pairs), rho=spearmanr(sim, con)[0]))
        if G == "HG002":
            for tag, keep in (("MATERNAL", lambda x: "_MATERNAL" in x),
                              ("PATERNAL", lambda x: "_PATERNAL" in x)):
                arms_h, Ch = collapse(labs, M, keep_labs=keep)
                Ch = (Ch + Ch.T) / 2
                ph = [(i, j) for i, j in itertools.combinations(range(len(arms_h)), 2) if chrom(arms_h[i]) != chrom(arms_h[j])]
                simh = np.array([1.0 - D[(arms_h[i], arms_h[j])] for i, j in ph])
                conh = np.array([Ch[i, j] for i, j in ph])
                hap_rows.append(dict(genome=G, subset=tag, n_hap_labels=sum(1 for x in labs if keep(x)),
                                     n_arms=len(arms_h), n_pairs=len(ph), rho=spearmanr(simh, conh)[0]))
                mats[tag] = (arms_h, Ch)
            # agreement between maternal-only and paternal-only arm matrices over shared cells
            am, Cm = mats["MATERNAL"]; ap, Cp = mats["PATERNAL"]
            common = sorted(set(range(len(am))), key=lambda i: am[i])
            # align by arm name
            im = {a: i for i, a in enumerate(am)}; ip = {a: i for i, a in enumerate(ap)}
            shared = sorted(set(am) & set(ap))
            x = [Cm[im[a], im[b]] for a, b in itertools.combinations(shared, 2)]
            y = [Cp[ip[a], ip[b]] for a, b in itertools.combinations(shared, 2)]
            print("HG002 maternal vs paternal arm-matrix cell Spearman", round(spearmanr(x, y)[0], 4),
                  "n cells", len(x), "shared arms", len(shared))
            hap_rows.append(dict(genome=G, subset="mat_vs_pat_cells", n_hap_labels=len(shared),
                                 n_arms=len(shared), n_pairs=len(x), rho=spearmanr(x, y)[0]))
    # CHM13 vs HG002 contact cell agreement on shared arm pairs
    a1, C1 = collapse(*mats["CHM13"]); C1 = (C1 + C1.T) / 2
    a2, C2 = collapse(*mats["HG002"]); C2 = (C2 + C2.T) / 2
    r1 = {a: i for i, a in enumerate(a1)}; r2 = {a: i for i, a in enumerate(a2)}
    shared = sorted(set(a1) & set(a2))
    x = [C1[r1[a], r1[b]] for a, b in itertools.combinations(shared, 2) if chrom(a) != chrom(b)]
    y = [C2[r2[a], r2[b]] for a, b in itertools.combinations(shared, 2) if chrom(a) != chrom(b)]
    print("CHM13 vs HG002 contact cell Spearman", round(spearmanr(x, y)[0], 4), "n cells", len(x))
    hap_rows.append(dict(genome="CHM13_vs_HG002", subset="contact_cells", n_hap_labels=len(shared),
                         n_arms=len(shared), n_pairs=len(x), rho=spearmanr(x, y)[0]))
    with open(f"{OUTDIR}/haplotype_reference.tsv", "w") as f:
        hdr = ["genome", "subset", "n_hap_labels", "n_arms", "n_pairs", "rho"]
        f.write("\t".join(hdr) + "\n")
        for r in hap_rows:
            f.write("\t".join(str(r[k]) for k in hdr) + "\n")


if __name__ == "__main__":
    main()
