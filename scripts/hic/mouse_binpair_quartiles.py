"""Mouse meiotic Hi-C: similarity-contact Spearman correlation within quartiles of the number of valid bin-pairs (hic_bins), per stage at 20 kb.
Statistic: Spearman rho of length-normalized contact and Jaccard inside each bin-pair quartile, averaged with quartile sizes as weights.
Null: the paper's permutation of similarity among PHR pairs of the same arm pair (10,000). Interval: bootstrap over chromosome ends (10,000), pair weight m_a * m_b.
Out: scripts/hic/mouse_binpair_quartiles.tsv"""
import csv, sys, time
import numpy as np
sys.path.insert(0, "scripts/hic")
from mouse_stage_profile_disambiguation import read_contacts, block_ids_from_arms, permute_within_blocks, weighted_spearman, spearman, STAGES
PERM, BOOT, SEED = 10000, 10000, 20261221
log = lambda m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), m, flush=True)
out = []
log(f"start: permutations {PERM}, bootstrap {BOOT}, seed {SEED}")
for s in STAGES:
    p = f"data/mouse_{s}_phr_20000bp_seqlevel.tsv"; c = read_contacts(__import__("pathlib").Path(p))
    bins = np.array([float(r["hic_bins"]) for r in csv.DictReader(open(p), delimiter="\t")])
    assert (bins > 0).all(), f"{p}: pairs without valid bin-pairs"
    q = np.empty(len(bins), int)
    for i, idx in enumerate(np.array_split(np.argsort(bins, kind="stable"), 4)): q[idx] = i  # quartiles, ties kept in file order
    x, y = c["contact"], c["jaccard"]
    stat = lambda yy, w=None: sum((w[q == i].sum() if w is not None else (q == i).sum()) * (weighted_spearman(x[q == i], yy[q == i], w[q == i]) if w is not None else spearman(x[q == i], yy[q == i])) for i in range(4)) / (w.sum() if w is not None else len(q))
    obs = stat(y); rng = np.random.default_rng(SEED); blk = block_ids_from_arms(c["arm_a"], c["arm_b"]); order = np.argsort(blk, kind="stable")
    null = np.array([stat(permute_within_blocks(y, blk, rng, order)) for _ in range(PERM)])
    pval = (1 + (null >= obs).sum()) / (PERM + 1)
    arms = sorted(set(c["arm_a"]) | set(c["arm_b"])); ai = {a: i for i, a in enumerate(arms)}; ia = np.array([ai[a] for a in c["arm_a"]]); ib = np.array([ai[b] for b in c["arm_b"]])
    bs = []
    for _ in range(BOOT):
        m = np.bincount(rng.integers(0, len(arms), len(arms)), minlength=len(arms)).astype(float); w = m[ia] * m[ib]
        try: bs.append(stat(y, w))
        except ValueError: pass
    assert len(bs) >= 0.9 * BOOT, f"{s}: only {len(bs)} usable bootstrap resamples"
    lo, hi = np.percentile(bs, [2.5, 97.5])
    row = dict(stage=s, pairs=len(y), arms=len(arms), arm_pairs=len(set(blk)), rho_pooled=spearman(x, y), rho_quartiles=obs, perm_p=pval, null_max=null.max(), boot_lo=lo, boot_hi=hi, boot_used=len(bs), quartile_sizes=",".join(str((q == i).sum()) for i in range(4)), quartile_rhos=",".join(f"{spearman(x[q == i], y[q == i]):.4f}" for i in range(4)))
    log(" ".join(f"{k}={v:.4f}" if isinstance(v, float) else f"{k}={v}" for k, v in row.items())); out.append(row)
with open("scripts/hic/mouse_binpair_quartiles.tsv", "w") as f:
    w = csv.DictWriter(f, out[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(out)
log("end")
