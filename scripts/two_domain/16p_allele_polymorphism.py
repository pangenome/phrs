#!/usr/bin/env python3
"""16p subtelomeric allele-size polymorphism, from the CHM13-coordinate PHR table.

Claim under test (Flint et al. 1997; Mefford & Trask 2002)
----------------------------------------------------------
"The largest and smallest alleles of the 16p subtelomere differ by 260 kb. The
long form accounts for ~30% of alleles."

Instrument
----------
``data/all-vs-all.1Mb.p95.id95.len.tsv`` has one row per telomere-anchored
500 kb flank (18,826 rows = all HPRCv2 haplotypes) with the extent of the
subtelomeric aligned block in flank coordinates, ``region_start``/``region_end``.
For chr16p this extent is bimodal, so it measures the 16p allele-size
polymorphism directly.

Output: sizes per haplotype, bimodality check (dip-free gap test), mode medians
and the long-allele fraction, plus per-individual zygosity (the two haplotypes
of one individual are independent measurements of the same locus).

    python3 scripts/two_domain/16p_allele_polymorphism.py \
        --table data/all-vs-all.1Mb.p95.id95.len.tsv --out-prefix data/chm13.16p_alleles
"""

from __future__ import annotations

import argparse
import collections
import csv
import statistics
import sys

import pandas as pd


def load(path, arm_suffix):
    recs = []
    with open(path) as fh:
        for x in csv.DictReader(fh, delimiter="\t"):
            seq = x["seq"]
            if not seq.endswith(arm_suffix):
                continue
            try:
                s, e = int(x["region_start"]), int(x["region_end"])
            except ValueError:
                continue
            parts = seq.rsplit("_", 2)
            sample = seq.split("#")[0]
            hap = seq.split("#")[1] if "#" in seq else "."
            recs.append({"haplotype": seq, "sample": sample, "hap": hap,
                         "arm": parts[1] + "_" + parts[2],
                         "size_kb": (e - s) / 1000.0,
                         "n_arms": len({a for a in x["arms_involved"].split(",") if a})})
    return pd.DataFrame(recs)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default="data/all-vs-all.1Mb.p95.id95.len.tsv")
    ap.add_argument("--arm", default="chr16_parm", help="arm suffix to analyse")
    ap.add_argument("--out-prefix", default=None)
    ap.add_argument("--split-kb", type=float, default=None,
                    help="short/long cut-off (default: widest gap in the size distribution)")
    args = ap.parse_args()

    df = load(args.table, args.arm)
    if df.empty:
        sys.exit("no rows for arm suffix %s" % args.arm)
    df = df.sort_values("size_kb").reset_index(drop=True)
    print("%s: %d haplotypes, %d individuals" % (args.arm, len(df), df["sample"].nunique()))

    sizes = df["size_kb"].to_numpy()
    print("  size range %.0f - %.0f kb, median %.0f kb" % (sizes.min(), sizes.max(),
                                                           statistics.median(sizes)))

    # bimodality: locate the widest gap that still leaves >= 5% of haplotypes on each side
    gaps = []
    for i in range(len(sizes) - 1):
        left = i + 1
        right = len(sizes) - left
        if left < 0.05 * len(sizes) or right < 0.05 * len(sizes):
            continue
        gaps.append((sizes[i + 1] - sizes[i], (sizes[i] + sizes[i + 1]) / 2.0, i + 1))
    gaps.sort(reverse=True)
    if not gaps:
        sys.exit("no usable gap")
    gap, split, idx = gaps[0]
    if args.split_kb is not None:
        split = args.split_kb
        idx = int((sizes < split).sum())
    print("  widest interior gap: %.0f kb at %.0f kb (%d short / %d long)"
          % (gap, split, idx, len(sizes) - idx))
    print("  -> gap/range = %.2f  (bimodality is credible when > 0.10)" % (gap / (sizes.max() - sizes.min())))

    short = sizes[:idx]
    long_ = sizes[idx:]
    print("  short mode: n=%d, median %.0f kb (IQR %.0f-%.0f)"
          % (len(short), statistics.median(short),
             *statistics.quantiles(short, n=4)[::2]))
    print("  long  mode: n=%d, median %.0f kb (IQR %.0f-%.0f)"
          % (len(long_), statistics.median(long_),
             *statistics.quantiles(long_, n=4)[::2]))
    print("  long-allele fraction = %.1f%%" % (100.0 * len(long_) / len(sizes)))
    print("  mode size difference = %.0f kb" % (statistics.median(long_) - statistics.median(short)))
    print("  reference (Flint/Mefford): difference 260 kb, long form ~30% of alleles")

    df["class"] = ["short" if s < split else "long" for s in sizes]
    per = df.groupby("sample")["class"].apply(list)
    zyg = collections.Counter()
    for cls in per:
        if len(cls) != 2:
            zyg["single_haplotype"] += 1
        elif cls[0] != cls[1]:
            zyg["heterozygote"] += 1
        else:
            zyg["homozygote_" + cls[0]] += 1
    print("  zygosity: %s" % dict(zyg))
    if per.map(len).eq(2).any():
        two = per[per.map(len).eq(2)]
        p = sum(1 for c in two if c[0] != c[1]) / len(two)
        q = len(long_) / len(sizes)
        print("  observed heterozygosity = %.2f (Hardy-Weinberg expectation from "
              "q=%.2f: 2q(1-q) = %.2f)" % (p, q, 2 * q * (1 - q)))

    if args.out_prefix:
        df.sort_values(["sample", "hap"]).to_csv(args.out_prefix + ".tsv", sep="\t", index=False)
        print("wrote %s.tsv" % args.out_prefix)


if __name__ == "__main__":
    main()
