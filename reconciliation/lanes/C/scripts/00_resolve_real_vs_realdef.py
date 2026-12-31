#!/usr/bin/env python3
"""Resolve step2 .real vs .real_def and recompute gate Mantel values from stored matrices.

Outputs:
  tables/real_vs_realdef_matrices.tsv  - comparison of haplotype-label contact matrices
  tables/gate_mantel_recomputed.tsv    - arm-level inter-chromosomal Mantel rho for stored flank/PHR matrices
"""
import csv, itertools, os
import numpy as np
from scipy.stats import spearmanr

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
FB = f"{SIM}/flank_bridge"
DIST = f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
OUT = f"{REPO}/reconciliation/lanes/C/tables"

STRIP = ("_MATERNAL", "_PATERNAL", "_HAP1", "_HAP2")
def arm(a):
    for s in STRIP: a = a.replace(s, "")
    return a
def chrom(a): return a.rsplit("_", 1)[0]

rowsd = list(csv.reader(open(DIST), delimiter="\t"))
cols = [c for c in rowsd[0] if c]
D = {(x[0], c): float(v) for x in rowsd[1:] for c, v in zip(cols, x[1:])}
KNOWN = {x[0] for x in rowsd[1:]}

def read_matrix(p):
    rows = list(csv.reader(open(p), delimiter="\t"))
    labs = [r[0] for r in rows[1:]]
    M = np.array([[float(x) for x in r[1:]] for r in rows[1:]], float)
    return labs, M

def collapse(labs, M):
    arms = list(dict.fromkeys(arm(a) for a in labs))
    ix = {a: i for i, a in enumerate(arms)}
    A = np.zeros((len(arms), len(arms))); N = np.zeros((len(arms), len(arms)))
    for i, a in enumerate(labs):
        for j, b in enumerate(labs):
            A[ix[arm(a)], ix[arm(b)]] += M[i, j]; N[ix[arm(a)], ix[arm(b)]] += 1
    return arms, A / np.maximum(N, 1)

def mantel(labs, M):
    arms, C = collapse(labs, M); C = (C + C.T) / 2
    pairs = [(i, j) for i, j in itertools.combinations(range(len(arms)), 2)
             if chrom(arms[i]) != chrom(arms[j]) and (arms[i], arms[j]) in D]
    s = np.array([1.0 - D[(arms[i], arms[j])] for i, j in pairs])
    c = np.array([C[i, j] for i, j in pairs])
    return spearmanr(s, c)[0], len(arms), len(pairs), C, arms

pairsets = {
    "step2.HG002.real": f"{FB}/step2/HG002.real/stats_50000/hg002_contact_matrix.tsv",
    "step2.HG002.real_def": f"{FB}/step2/HG002.real_def/stats_50000/hg002_contact_matrix.tsv",
    "step2.HG002.301": f"{FB}/step2/HG002.301/stats_50000/hg002_contact_matrix.tsv",
    "upstream.flank.HG002.50000": f"{SIM}/upstream/flank_HG002_50000/hg002_contact_matrix.tsv",
    "upstream.PHR.HG002.50000": f"{SIM}/upstream/HG002_50000/hg002_contact_matrix.tsv",
    "step2.CHM13.real": f"{FB}/step2/CHM13.real/stats_50000/chm13_contact_matrix.tsv",
    "step2.CHM13.real_def": f"{FB}/step2/CHM13.real_def/stats_50000/chm13_contact_matrix.tsv",
    "step2.CHM13.301": f"{FB}/step2/CHM13.301/stats_50000/chm13_contact_matrix.tsv",
    "upstream.flank.CHM13.50000": f"{SIM}/upstream/flank_CHM13_50000/chm13_contact_matrix.tsv",
    "upstream.PHR.CHM13.50000": f"{SIM}/upstream/CHM13_50000/chm13_contact_matrix.tsv",
}
# some CHM13 matrices might be named differently; resolve
def find_alt(p):
    if os.path.exists(p): return p
    d = os.path.dirname(p); b = os.path.basename(p).replace("chm13_", "chm13_")
    cand = [os.path.join(d, x) for x in os.listdir(d) if x.endswith("contact_matrix.tsv")] if os.path.isdir(d) else []
    return cand[0] if len(cand) == 1 else p

mats = {}
for k, p in pairsets.items():
    p = find_alt(p)
    if os.path.exists(p):
        mats[k] = read_matrix(p)
    else:
        print("MISSING", k, p)

# matrix comparison table: rho, mantel, diagonal element chr1_p MATERNAL x PATERNAL
# choose an informative homolog-arm element and PHR-vs-flank distinguishing value
with open(f"{OUT}/real_vs_realdef_matrices.tsv", "w") as o:
    o.write("key\tfile\tlabs\tmantel_rho\tarm_elems\trho_vs_real_def\trho_vs_upstream_flank\trho_vs_upstream_PHR\tchr1_p_homolog_elem\n")
    # references for Spearman over flattened off-diagonal entries (arm-level matrices)
    refs = {}
    for k in ("step2.HG002.real_def", "upstream.flank.HG002.50000", "upstream.PHR.HG002.50000",
              "step2.CHM13.real_def", "upstream.flank.CHM13.50000", "upstream.PHR.CHM13.50000"):
        if k in mats:
            labs, M = mats[k]; arms, C = collapse(labs, M); refs[k] = C
    files = dict(pairsets)
    for k, (labs, M) in mats.items():
        p = files.get(k, "")
        rho, na, npair, C, arms = mantel(labs, M)
        g = "HG002" if "HG002" in k else "CHM13"
        gd = "hg002" if g == "HG002" else "chm13"
        refnames = [f"step2.{g}.real_def", f"upstream.flank.{g}.50000", f"upstream.PHR.{g}.50000"]
        def corr(ref):
            if ref not in refs: return np.nan
            R = refs[ref]
            # align arms
            common = [a for a in arms if a in set(arm(x) for x in labs) and a in [arm(x) for x in labs]]
            # reuse collapse with same arm order
            A = C; B = R
            # align by arm name
            ia = {a: i for i, a in enumerate(arms)}
            rb_labs, rb_M = mats[ref]; rarms, rC = collapse(rb_labs, rb_M); ib = {a: i for i, a in enumerate(rarms)}
            u = sorted(set(arms) & set(rarms))
            xa = np.array([A[ia[a], ia[b]] for i, a in enumerate(u) for b in u[i+1:]])
            xb = np.array([B[ib[a], ib[b]] for i, a in enumerate(u) for b in u[i+1:]])
            return spearmanr(xa, xb)[0]
        # homolog element
        labs0 = labs
        try:
            i = labs0.index("chr1_MATERNAL_p"); j = labs0.index("chr1_PATERNAL_p"); hom = M[i, j]
        except ValueError:
            hom = np.nan
        o.write(f"{k}\t{p}\t{len(labs)}\t{rho:.6g}\t{na}\t{corr(refnames[0]):.6g}\t{corr(refnames[1]):.6g}\t{corr(refnames[2]):.6g}\t{hom:.6g}\n")

# gate Mantel recomputation from upstream flank matrices + global test values
with open(f"{OUT}/gate_mantel_recomputed.tsv", "w") as o:
    o.write("genome\tres\tmatrix\tmantel_rho\tn_arms\tn_pairs\tglobal_test_mantel\tglobal_test_within\tglobal_test_between\n")
    for g, gd in (("HG002", "hg002"), ("CHM13", "chm13")):
        for res in (50000, 20000, 10000):
            d = f"/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/cascade_flank/flank_{g}_hic_{res}"
            p = f"{d}/{gd}_contact_matrix.tsv"
            labs, M = read_matrix(p)
            rho, na, npair, C, arms = mantel(labs, M)
            gt = os.path.join(d, f"{gd}_global_test.tsv")
            gm = gw = gb = np.nan
            if os.path.exists(gt):
                for line in open(gt):
                    f = line.rstrip("\n").split("\t")
                    if f[0] == "mantel": gm = float(f[5])
                    if f[0] == "within_vs_between": gw, gb = float(f[1]), float(f[2])
            o.write(f"{g}\t{res}\t{p}\t{rho:.6g}\t{na}\t{npair}\t{gm}\t{gw}\t{gb}\n")
print(open(f"{OUT}/real_vs_realdef_matrices.tsv").read())
print(open(f"{OUT}/gate_mantel_recomputed.tsv").read())
