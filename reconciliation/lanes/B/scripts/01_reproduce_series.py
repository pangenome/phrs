#!/usr/bin/env python3
"""Reproduce the 50 kb flank-bridge series (series2_{G}_50000_a{0,3}.tsv) from the raw inputs with
laneB_lib.py. Prints mismatches against the committed copies in data/audit_sources/flank_bridge/.
"""
import csv, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from laneB_lib import GenomeData, rho_from_selected, matrix_from_indices
from scipy.stats import spearmanr

REPO_FB = "/home/erikg/phrs/data/audit_sources/flank_bridge"
FIELDS = {
    "pairs_universe": lambda d, A, m, mask: d.nP,
    "pairs_step": lambda d, A, m, mask: int((mask & A["karm"]).sum()),
    "pairs_weight": lambda d, A, m, mask: int((mask & A["karm"] & d.wfin).sum()),
    "n_arms": lambda d, A, m, mask: A["nA"],
    "n_pairs": lambda d, A, m, mask: len(A["pairs"]),
    "rho": lambda d, A, m, mask: d.rho_matrix(A, d.make_matrix(A, mask)),
    "n_empty_pairs": lambda d, A, m, mask: int((d.make_matrix(A, mask)[A["II"], A["JJ"]] == 0).sum()),
    "n_arms_no_contact": lambda d, A, m, mask: int(sum(1 for i in range(A["nA"]) if d.make_matrix(A, mask)[i].sum() == 0)),
}


def cls_per_pair(A, d):
    out = -np.ones(d.nP, int)
    for k in range(d.nP):
        i, j = A["a1"][k], A["a2"][k]
        if i >= 0 and j >= 0 and i != j:
            c = A["cls_map"].get(frozenset((i, j)), None)
            if c is not None:
                out[k] = c
    return out


def main():
    ok = True
    for G in ("CHM13", "HG002"):
        d = GenomeData(G, 50000)
        print(f"# {G}: {d.nP} pairs in window bins, {int(d.m_in.sum())} inside exact window")
        for armset in (0, 3):
            A = d.arm_setup(armset)
            cls_pp = cls_per_pair(A, d)
            ref_f = f"{REPO_FB}/series2_{G}_50000_a{armset}.tsv"
            ref = {r["step"]: r for r in csv.DictReader(open(ref_f), delimiter="\t")}
            for name, mask in d.steps_all:
                if name not in ref:
                    print(f"MISSING ref step {G} a{armset} {name}")
                    ok = False
                    continue
                r = ref[name]
                got = {k: f(d, A, None, mask) for k, f in FIELDS.items()}
                got["kept_low"] = int((mask & (cls_pp == 0)).sum())
                got["kept_third"] = int((mask & (cls_pp == 1)).sum())
                got["kept_top"] = int((mask & (cls_pp == 2)).sum())
                # compare
                for k in ["pairs_universe", "pairs_step", "pairs_weight", "n_arms", "n_pairs",
                          "n_empty_pairs", "n_arms_no_contact", "kept_low", "kept_third", "kept_top"]:
                    if int(float(r[k])) != got[k]:
                        print(f"MISMATCH {G} a{armset} {name} {k}: ref {r[k]} got {got[k]}")
                        ok = False
                if abs(float(r["rho"]) - got["rho"]) > 1e-5:
                    print(f"MISMATCH {G} a{armset} {name} rho: ref {r['rho']} got {got['rho']:.6g}")
                    ok = False
        print(f"# {G}: done")
    print("ALL OK" if ok else "MISMATCHES FOUND")


if __name__ == "__main__":
    main()
