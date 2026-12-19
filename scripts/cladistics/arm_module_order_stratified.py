#!/usr/bin/env python3
"""Order concordance within against between communities, with the community label permuted within strata of the number of
shared partner arms (pairs with the same number of shared partners exchange labels only among themselves).
Statistic: the Mann-Whitney rank sum of within-community pairs (the statistic of the unstratified test, ranks over all pairs with
ties averaged); one-sided p = share of permutations with a rank sum at least as large as the observed one (observed counted once).
The medians are reported as description.
usage: arm_module_order_stratified.py ORDER_TSV N_PERM SEED"""
import collections, csv, random, statistics as st, sys, time
tsv, nperm, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
log = lambda m: print(f"{time.strftime('%Y-%m-%d %H:%M:%S %Z')} {m}", file=sys.stderr, flush=True)
rows = list(csv.DictReader(open(tsv), delimiter="\t")); log(f"input {tsv}: {len(rows)} arm pairs, {nperm} permutations, seed {seed}")
strata = collections.defaultdict(list)
for r in rows: strata[r["n_shared_partners"]].append((r["community_relation"] == "same", float(r["order_rho"])))
allp = [p for s in strata.values() for p in s]; vals = sorted(v for _, v in allp); rk = {}
for i, v in enumerate(vals): rk.setdefault(v, []).append(i + 1)
rk = {v: sum(r) / len(r) for v, r in rk.items()}; diff = lambda pairs: sum(rk[v] for s, v in pairs if s)
obs = diff(allp); rng = random.Random(seed); ge = 0
for _ in range(nperm):
    perm = []
    for s in strata.values():
        lab = [x for x, _ in s]; rng.shuffle(lab); perm += [(l, v) for l, (_, v) in zip(lab, s)]
    ge += diff(perm) >= obs
mixed = [k for k, s in strata.items() if any(x for x, _ in s) and not all(x for x, _ in s)]
print("n_pairs\tn_within\tn_between\tmedian_within\tmedian_between\tdifference\trank_sum_within\tn_strata\tn_mixed_strata\tn_perm\tp_one_sided_stratified")
print(f"{len(allp)}\t{sum(x for x, _ in allp)}\t{sum(not x for x, _ in allp)}\t{st.median(v for x, v in allp if x):.4f}\t{st.median(v for x, v in allp if not x):.4f}\t{st.median(v for x, v in allp if x) - st.median(v for x, v in allp if not x):.4f}\t{obs:.1f}\t{len(strata)}\t{len(mixed)}\t{nperm}\t{(ge + 1) / (nperm + 1):.4f}")
log(f"observed rank sum {obs:.1f}, permutations at least as large {ge}, p {(ge + 1) / (nperm + 1):.4f}; {len(mixed)} of {len(strata)} strata hold both labels")
