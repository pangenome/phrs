#!/usr/bin/env python3
"""Lane A checkpoint: recompute the overlapping-bin flank Mantel rho of the contact-free
simulations and of the real control from the stored step2 contact matrices, and compare
with step2_mantel_inter.tsv."""
import csv, glob, itertools, os
import numpy as np
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUTDIR = os.path.join(LANE, "tables")
MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
REPO = "/home/erikg/phrs"
STRIP = ("_MATERNAL", "_PATERNAL")
arm = lambda a: [a := a.replace(s, "") for s in STRIP][-1]
chrom = lambda a: a.rsplit("_", 1)[0]


def collapse(labs, M):
    arms = list(dict.fromkeys(arm(a) for a in labs))
    ix = {a: i for i, a in enumerate(arms)}
    A = np.zeros((len(arms), len(arms))); N = np.zeros((len(arms), len(arms)), int)
    for i, x in enumerate(labs):
        for j, y in enumerate(labs):
            A[ix[arm(x)], ix[arm(y)]] += M[i, j]; N[ix[arm(x)], ix[arm(y)]] += 1
    return arms, A / N


Drows = list(csv.reader(open(f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"), delimiter="\t"))
cols = [c for c in Drows[0] if c]
D = {(r[0], c): float(v) for r in Drows[1:] for c, v in zip(cols, r[1:])}

stored = {}
for x in csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/tables/step2_mantel_inter.tsv"), delimiter="\t"):
    stored[(x["run"], int(x["res"]))] = x

rows = []
for G in ("CHM13", "HG002"):
    for seed in ("301", "302", "303", "real_def", "real"):
        run = f"{G}.{seed}"
        for res in (50000, 20000, 10000):
            mf = glob.glob(f"{MOOSE}/simhic_final33/flank_bridge/step2/{run}/stats_{res}/*_contact_matrix.tsv")
            if not mf:
                rows.append(dict(run=run, res=res, rho_mine=np.nan, rho_stored=float(stored[(run, res)]["rho"]),
                                 n_pairs=0, note="never ran (real control with mad-max 0 / PHR windows)"))
                continue
            raw = list(csv.reader(open(mf[0]), delimiter="\t"))
            labs = [r[0] for r in raw[1:]]
            M = np.array([[float(x) for x in r[1:]] for r in raw[1:]])
            arms, C = collapse(labs, M); C = (C + C.T) / 2
            pairs = [(i, j) for i, j in itertools.combinations(range(len(arms)), 2)
                     if chrom(arms[i]) != chrom(arms[j]) and (arms[i], arms[j]) in D]
            s = np.array([1.0 - D[(arms[i], arms[j])] for i, j in pairs])
            c = np.array([C[i, j] for i, j in pairs])
            rho = spearmanr(s, c)[0]
            st = stored.get((run, res))
            rows.append(dict(run=run, res=res, rho_mine=rho,
                             rho_stored=float(st["rho"]) if st else np.nan,
                             n_pairs=len(pairs), note=""))
            print(run, res, f"rho {rho:.6f} stored {rows[-1]['rho_stored']:.6f} n {len(pairs)}", flush=True)
hdr = ["run", "res", "rho_mine", "rho_stored", "n_pairs", "note"]
with open(f"{OUTDIR}/sim_mantel_check.tsv", "w") as f:
    f.write("\t".join(hdr) + "\n")
    for r in rows:
        f.write("\t".join(str(r[k]) for k in hdr) + "\n")
