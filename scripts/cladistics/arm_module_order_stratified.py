#!/usr/bin/env python3
"""Order concordance within against between communities, with the community label permuted within strata of the number of
shared partner arms (pairs with the same number of shared partners exchange labels only among themselves).
Statistic: median order rho of within-community pairs minus median of between-community pairs; one-sided p = share of
permutations with a difference at least as large as the observed one (with the observed counted once).
usage: arm_module_order_stratified.py ORDER_TSV N_PERM SEED"""
import collections, csv, random, statistics as st, sys, time
tsv, nperm, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
log = lambda m: print(f"{time.strftime('%Y-%m-%d %H:%M:%S %Z')} {m}", file=sys.stderr, flush=True)
rows = list(csv.DictReader(open(tsv), delimiter="\t")); log(f"input {tsv}: {len(rows)} arm pairs, {nperm} permutations, seed {seed}")
strata = collections.defaultdict(list)
for r in rows: strata[r["n_shared_partners"]].append((r["community_relation"] == "same", float(r["order_rho"])))
diff = lambda pairs: st.median(v for s, v in pairs if s) - st.median(v for s, v in pairs if not s)
allp = [p for s in strata.values() for p in s]; obs = diff(allp); rng = random.Random(seed); ge = 0
for _ in range(nperm):
    perm = []
    for s in strata.values():
        lab = [x for x, _ in s]; rng.shuffle(lab); perm += [(l, v) for l, (_, v) in zip(lab, s)]
    ge += diff(perm) >= obs
mixed = [k for k, s in strata.items() if any(x for x, _ in s) and not all(x for x, _ in s)]
print("n_pairs\tn_within\tn_between\tmedian_within\tmedian_between\tdifference\tn_strata\tn_mixed_strata\tn_perm\tp_one_sided_stratified")
print(f"{len(allp)}\t{sum(x for x, _ in allp)}\t{sum(not x for x, _ in allp)}\t{st.median(v for x, v in allp if x):.4f}\t{st.median(v for x, v in allp if not x):.4f}\t{obs:.4f}\t{len(strata)}\t{len(mixed)}\t{nperm}\t{(ge + 1) / (nperm + 1):.4f}")
log(f"observed difference {obs:.4f}, permutations at least as large {ge}, p {(ge + 1) / (nperm + 1):.4f}; {len(mixed)} of {len(strata)} strata hold both labels")
