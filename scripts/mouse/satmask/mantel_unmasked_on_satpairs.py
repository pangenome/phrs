#!/usr/bin/env python3
"""Arm-level Mantel, mouse, 20 kb: unmasked contact on the 318 arm pairs that keep contact after dropping bins >= 50% satellite.
The letter (Referee #1, major point 6) compares 0.80-0.81 (satellite bins dropped, mantel_all_summary.tsv variant sat050_orig) with the
unmasked contact on the same arm pairs. This script writes that comparison as a table. Same functions, seed and permutations as
mantel_satmask.py. usage: mantel_unmasked_on_satpairs.py DIST SAT_DIR UNMASKED_DIR OUT.tsv
DIST = satmask/gate/mouse.dist_matrix.tsv (published), SAT_DIR = satmask/contact_sat_origphr, UNMASKED_DIR = repo data/ (published tables)."""
import sys
from pathlib import Path
import numpy as np
from mantel_satmask import STAGES, read_dist, read_contact, mantel, log

dist_p, sat_dir, un_dir, out = sys.argv[1:5]
log(f"dist {dist_p}, satellite-dropped tables {sat_dir}, unmasked tables {un_dir}, out {out}, 10,000 permutations, seed 20260518")
rng = np.random.default_rng(20260518)
arms, dist = read_dist(dist_p)
rows = ["stage\tres_kb\tn_arm_pairs\trho_unmasked\tp_unmasked\trho_sat_dropped\tp_sat_dropped"]
for stage in STAGES:
    f = f"mouse_{stage}_phr_20000bp_seqlevel.tsv"
    sat = read_contact(Path(sat_dir) / f); un = read_contact(Path(un_dir) / f)
    keys = sorted(k for k in sat if k in dist and k[0] != k[1])
    miss = [k for k in keys if k not in un]
    if miss:
        raise SystemExit(f"FATAL {stage}: {len(miss)} arm pairs of the satellite-dropped set have no unmasked contact: {miss[:5]}")
    x = [1.0 - dist[k] for k in keys]
    ou, pu = mantel(x, [un[k] for k in keys], 10000, rng)[:2]
    os_, ps = mantel(x, [sat[k] for k in keys], 10000, rng)[:2]
    log(f"{stage}: {len(keys)} arm pairs, unmasked rho {ou:.4f} p {pu:.5f}, satellite dropped rho {os_:.4f} p {ps:.5f}")
    rows.append(f"{stage}\t20\t{len(keys)}\t{ou:.4f}\t{pu:.5f}\t{os_:.4f}\t{ps:.5f}")
Path(out).write_text("\n".join(rows) + "\n"); log(f"wrote {out}")
