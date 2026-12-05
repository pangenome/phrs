#!/usr/bin/env python3
"""Test the f7501-block claim (Flint et al. 1997; Mefford & Trask 2002).

Claim
-----
A low-copy block, f7501, is present in 7-11 copies in the human genome. It is
CONSISTENTLY found in the subtelomeres of chr3q, chr15q and chr19p, and it is
VARIABLY located on at least 11 other chromosome ends (recent recipients or old
unfixed alleles). It contains genes. It is single-copy in non-human primates.

What this tests
---------------
1. Is there a genuinely shared BLOCK on chr3q + chr15q + chr19p (nodes covered
   by all three core arms), and how long is it?
2. How many chromosome ends carry that block? The claim says 7-11 copies. Copy
   number here = arms covering >= --min-frac of the block base pairs.
3. Are the extra copies subtelomeric, and how far from the telomere?
4. How does the block compare with the broad telomeric blocks (the opposite
   polarity: short, present on almost every end)?

Why the whole-PHR table cannot do this
--------------------------------------
``arms_involved`` in data/all-vs-all.1Mb.p95.id95.len.tsv is a union over a
merged telomere-anchored interval, so intersecting it for chr3q/15q/19p returns
31 arms: every PHR carries many blocks. The unit must be a graph node.

Input
-----
``<prefix>.nodes.tsv`` from graph_block_sharing.py. The optional
``<prefix>.nodearms.tsv`` (produced with
``--node-arms chr3_q,chr15_q,chr19_p``) only adds "distance from the telomere"
for those few arms; copy number does not need it.

    python3 scripts/two_domain/graph_block_sharing.py --gfa graph.gfa \
        --out-prefix OUT --node-arms chr3_q,chr15_q,chr19_p
    python3 scripts/two_domain/f7501_sharing.py --nodes OUT.nodes.tsv \
        --nodearms OUT.nodearms.tsv --out-prefix OUT.f7501

Caveat: "single-copy in non-human primates" is NOT testable here. The repo has
human assemblies only; that part needs the primate assemblies (or Flint's
original Southern blots).
"""

from __future__ import annotations

import argparse
import sys

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nodes", required=True)
    ap.add_argument("--nodearms", default=None)
    ap.add_argument("--core-arms", default="chr3_q,chr15_q,chr19_p")
    ap.add_argument("--max-arms", type=int, default=12,
                    help="a core node counts as part of the low-copy block when n_arms <= "
                         "MAX_ARMS (default 12, the upper bound of the claimed 7-11 copies)")
    ap.add_argument("--min-frac", type=float, default=0.50,
                    help="an arm carries the block when it covers >= MIN_FRAC of its base pairs")
    ap.add_argument("--control-dist-kb", type=float, default=10.0)
    ap.add_argument("--out-prefix")
    args = ap.parse_args()

    core = [a.strip() for a in args.core_arms.split(",") if a.strip()]
    nd = pd.read_csv(args.nodes, sep="\t")
    nd["arm_set"] = nd["arms"].fillna("").apply(lambda s: set(s.split(",")) if s else set())

    core_mask = nd["arm_set"].apply(lambda s: set(core).issubset(s))
    core_all = nd[core_mask]
    if core_all.empty:
        sys.exit("no node is covered by all of %s" % ",".join(core))
    lowc = core_all[core_all["n_arms"] <= args.max_arms]

    def kb(df):
        return float(df["node_len"].sum()) / 1000.0

    print("core arms: %s" % ",".join(core))
    print("shared by all core arms : %d nodes, %.1f kb, node breadth median %.0f (range %d-%d)"
          % (len(core_all), kb(core_all), core_all["n_arms"].median(),
             core_all["n_arms"].min(), core_all["n_arms"].max()))
    print("  of which low copy (<=%d arms): %d nodes, %.1f kb  <- f7501 candidate"
          % (args.max_arms, len(lowc), kb(lowc)))
    if lowc.empty:
        sys.exit("no low-copy core node; raise --max-arms")
    blk = lowc
    blk_kb = kb(blk)

    # ---- copy number ---------------------------------------------------------
    rows = []
    arms = sorted({a for s in blk["arm_set"] for a in s})
    for arm in arms:
        bp = float(blk.loc[blk["arm_set"].apply(lambda s: arm in s), "node_len"].sum()) / 1000.0
        rows.append({"arm": arm, "bp_kb": bp, "coverage_frac": bp / blk_kb if blk_kb else 0.0,
                     "is_core": arm in core})
    cov = pd.DataFrame(rows).sort_values("coverage_frac", ascending=False)
    if args.nodearms:
        na = pd.read_csv(args.nodearms, sep="\t")
        dist = na.groupby("arm")["mean_dist_kb"].mean()
        cov["mean_dist_kb"] = [float(dist.get(a, "nan")) for a in cov["arm"]]
    carriers = cov[cov["coverage_frac"] >= args.min_frac]

    print()
    print("copies: %d chromosome ends carry >= %.0f%% of the block "
          "(claim: 7-11 copies total)" % (len(carriers), 100 * args.min_frac))
    print(cov.head(25).to_string(index=False, float_format=lambda v: "%.3f" % v))
    fixed = carriers[carriers["is_core"]]
    variable = carriers[~carriers["is_core"]]
    print()
    print("fixed copies   (claim chr3q, chr15q, chr19p): %d -> %s"
          % (len(fixed), ",".join(sorted(fixed["arm"]))))
    print("variable copies (claim >= 11 other ends)    : %d -> %s"
          % (len(variable), ",".join(variable["arm"]) if len(variable) else "(none)"))
    partial = cov[(cov["coverage_frac"] < args.min_frac) & (cov["coverage_frac"] > 0.05)]
    print("partial carriers (frac 5-50%%, candidate recent/unfixed alleles): %d -> %s"
          % (len(partial), ",".join(partial["arm"]) if len(partial) else "(none)"))
    if "mean_dist_kb" in cov and len(variable):
        print("  distance from the telomere, variable copies: median %.1f kb "
              "(subtelomeric when < 500 kb)" % variable["mean_dist_kb"].median())

    # ---- control: broad telomeric block, opposite polarity -------------------
    ctrl = nd[nd["mean_dist_kb"] <= args.control_dist_kb]
    print()
    print("control, broad telomeric nodes (<=%.0f kb from the telomere): n=%d, "
          "median breadth %.0f, median node %.1f kb"
          % (args.control_dist_kb, len(ctrl), ctrl["n_arms"].median(),
             ctrl["node_len"].median() / 1000.0))
    print("  f7501 candidate: median breadth %.0f, median node %.1f kb, total %.1f kb"
          % (blk["n_arms"].median(), blk["node_len"].median() / 1000.0, blk_kb))

    if args.out_prefix:
        cov.to_csv(args.out_prefix + ".carriers.tsv", sep="\t", index=False)
        blk.drop(columns=["arm_set"]).to_csv(args.out_prefix + ".core_nodes.tsv", sep="\t", index=False)
        print("wrote %s.{carriers,core_nodes}.tsv" % args.out_prefix)


if __name__ == "__main__":
    main()
