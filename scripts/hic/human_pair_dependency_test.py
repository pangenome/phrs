#!/usr/bin/env python3
"""Referee 1 major point 7 for the human per-pair correlations (Fig. 3A, ED1): the same dependency-preserving
inference used for the mouse stages (scripts/hic/mouse_stage_profile_disambiguation.py, functions reused as is):
a permutation that shuffles the similarity of each inter-chromosomal PHR pair only among pairs of the same arm pair,
a bootstrap that resamples arms (chromosome ends; the two HG002 haplotypes of an end share the arm label, so they are
resampled together), and the Spearman slope with two-way cluster-robust variance over the two arms of each pair.
usage: human_pair_dependency_test.py OUT.tsv NAME=SEQLEVEL_TSV [NAME=SEQLEVEL_TSV ...]"""
import csv, importlib.util, sys, time
from pathlib import Path
import numpy as np
spec = importlib.util.spec_from_file_location("m", Path(__file__).with_name("mouse_stage_profile_disambiguation.py"))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
PERMS, BOOTS, SEED = 10000, 10000, 20261211
out = sys.argv[1]
log = lambda s: print(f"[{time.strftime('%F %T')}] {s}", flush=True)
log(f"permutations {PERMS}, bootstrap {BOOTS}, seed {SEED}")
with open(out, "w") as fo:
    fo.write("dataset\tpairs\tarms\tarm_pairs\trho\tp_perm_within_arm_pair\tnull_mean\tboot_ci95_lo\tboot_ci95_hi\t"
             "cluster_se\tcluster_ci95_lo\tcluster_ci95_hi\tp_cluster_t\n")
    for arg in sys.argv[2:]:
        name, path = arg.split("=", 1)
        rows = list(csv.DictReader(open(path), delimiter="\t"))
        keep = [r for r in rows if r["chr_a"] != r["chr_b"] and r["hic_contact_norm"] != ""]
        log(f"{name}: {path}: {len(rows)} rows, kept {len(keep)} inter-chromosomal pairs with contact "
            f"(dropped {len(rows) - len(keep)}: same chromosome or no contact value)")
        x = np.array([float(r["jaccard"]) for r in keep]); y = np.array([float(r["hic_contact_norm"]) for r in keep])
        aa = np.array([r["arm_a"] for r in keep]); ab = np.array([r["arm_b"] for r in keep])
        arms = sorted(set(aa) | set(ab)); blocks = m.block_ids_from_arms(aa, ab)
        rng = np.random.default_rng(SEED)
        st = m.stratified_test(x, y, blocks, PERMS, rng)
        bs = m.cluster_bootstrap(x, y, aa, ab, arms, BOOTS, rng)
        dy = m.dyadic_stage(dict(jaccard=x, contact=y, arm_a=aa, arm_b=ab))
        lo, hi = dy["ci95_t_clusters"]
        log(f"{name}: rho {st['rho']:.3f}, {len(arms)} arms, {len(set(blocks))} arm pairs, p within arm pair {st['p_perm']:.2g} "
            f"(null mean {st['null_mean']:.3f}), arm bootstrap 95% {bs['boot_ci95'][0]:.3f} to {bs['boot_ci95'][1]:.3f}, "
            f"clustered SE {dy['se_conservative']:.3f} (95% {lo:.3f} to {hi:.3f}, p {dy['p_t_clusters']:.2g})")
        fo.write(f"{name}\t{len(keep)}\t{len(arms)}\t{len(set(blocks))}\t{st['rho']:.4f}\t{st['p_perm']:.6g}\t{st['null_mean']:.4f}\t"
                 f"{bs['boot_ci95'][0]:.4f}\t{bs['boot_ci95'][1]:.4f}\t{dy['se_conservative']:.4f}\t{lo:.4f}\t{hi:.4f}\t{dy['p_t_clusters']:.6g}\n")
log(f"wrote {out}")
