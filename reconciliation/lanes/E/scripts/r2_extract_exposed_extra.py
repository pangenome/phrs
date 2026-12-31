#!/usr/bin/env python3
"""Extract supporting reads for adequately exposed non-target pp cells that
showed a ligation-compatible direction (chr11_p--chr12_p, chr12_p--chr18_p).

These emerged from the diploid exposure-threshold Mantel as the only cells with
retained exposure >= 10 and same-direction fraction > 50% (leptotene: 68/87 and
17/28).  They are not among the top-contributing target cells, so they were not
in r2_target_cells.tsv; this script recovers their supporting molecules and
computes the same cut-distance/direction features for preservation in the report.
"""
import collections, csv, gzip, os, re, sys
import numpy as np
sys.path.insert(0, "scripts")
import r2_extract_diploid_phr as ex

WORK = "work"
TAB = "tables"
EXTRA = {("chr11_p", "chr12_p"), ("chr12_p", "chr18_p"), ("chr11_p", "chr18_p")}
ARMS = {a for p in EXTRA for a in p}
RUNS = ex.RUNS


def main():
    _, by_chrom = ex.load_intervals()
    sat_frac = ex.load_sat_frac()
    ranks = ex.chrom_ranks()
    z = np.load(f"{WORK}/r2_gatc_index.npz")
    gatc = {k: z[k] for k in z.files}

    def gcdist(arr, pos, strand):
        c = pos - 1
        if strand == "+":
            i = int(np.searchsorted(arr, c, side="left"))
            return 10 ** 6 if i >= len(arr) else int(arr[i] - c)
        e = c + 1
        i = int(np.searchsorted(arr, e, side="left")) - 1
        return 10 ** 6 if i < 0 else int(e - arr[i])

    rows = []
    for run in RUNS:
        stage, rep = run.split("_rep")
        avp = f"{ex.HIC}/hicpro_output_{run}/hic_results/data/001/001.allValidPairs"
        idx = ex.AvpIndex(avp, ranks)
        for chrom, ivs in by_chrom.items():
            ivs2 = [iv for iv in ivs if iv["arm"] in ARMS]
            for iv in ivs2:
                off = idx.lower_bound(chrom, iv["phr_start0"] + 1)
                idx.fh.seek(off)
                while True:
                    line = idx.fh.readline()
                    if not line: break
                    x = line.rstrip("\n").split("\t")
                    if len(x) < 12: continue
                    if x[1] != chrom: break
                    pos1 = int(x[2])
                    if pos1 > iv["phr_end0"]: break
                    c2 = x[4]
                    if c2 not in by_chrom: continue
                    pos2 = int(x[5])
                    iv2 = None
                    for q in by_chrom[c2]:
                        if q["phr_start0"] < pos2 <= q["phr_end0"]:
                            iv2 = q; break
                    if iv2 is None or iv["base_chrom"] == iv2["base_chrom"]: continue
                    ap = tuple(sorted((iv["arm"], iv2["arm"])))
                    if ap not in EXTRA: continue
                    st1, st2 = x[3], x[6]
                    away1 = (st1 == "+") == iv["arm"].endswith("p")
                    away2 = (st2 == "+") == iv2["arm"].endswith("p")
                    b1 = (pos1 - 1) // ex.RES; b2 = (pos2 - 1) // ex.RES
                    sat1 = sat_frac[chrom][b1] >= 0.5; sat2 = sat_frac[c2][b2] >= 0.5
                    retained = int(not sat1 and not sat2)
                    mq1 = int(x[10]) if x[10].isdigit() else -1
                    mq2 = int(x[11]) if x[11].isdigit() else -1
                    d1 = gcdist(gatc[chrom], pos1, st1); d2 = gcdist(gatc[c2], pos2, st2)
                    rows.append((run, stage, rep, x[0], chrom, pos1, st1, iv["arm"],
                                 c2, pos2, st2, iv2["arm"], "".join(sorted((ap[0][-1], ap[1][-1]))),
                                 f"{ap[0]}--{ap[1]}", int(away1 == away2), int(st1 == st2),
                                 retained, mq1, mq2, min(mq1, mq2), d1, d2, d1 + d2,
                                 int(d1 + d2 <= 500), int(d1 + d2 <= 1000), int(d1 + d2 <= 2000),
                                 int(away1 == away2 and d1 + d2 <= 1000)))
        idx.close()
    cols = ["run", "stage", "rep", "read", "chrom1", "pos1", "strand1", "arm1",
            "chrom2", "pos2", "strand2", "arm2", "pair_kind", "arm_pair",
            "same_dir_telomere", "same_strand", "sat050_retained", "mapq1", "mapq2", "mapq_min",
            "cut1", "cut2", "cutsum", "le500", "le1000", "le2000", "same_dir_le1000"]
    with open(f"{TAB}/r2_extra_exposed_cell_reads.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(v) for v in r) + "\n")
    print("rows", len(rows))
    by = collections.defaultdict(collections.Counter)
    for r in rows:
        if r[16] != 1: continue
        k = r[13]
        c = by[k]; c["n"] += 1; c["same_dir"] += r[14]; c["le500"] += r[23]; c["le1000"] += r[24]
        c["le2000"] += r[25]; c["same_dir_le1000"] += r[26]
        c["mq_le1"] += r[19] <= 1; c["mq_ge20"] += r[19] >= 20
    with open(f"{TAB}/r2_extra_exposed_cell_summary.tsv", "w") as o:
        o.write("arm_pair\tn_retained\tsame_dir\tsame_dir_pct\tle500\tle1000\tle2000\tsame_dir_le1000\tmq_le1\tmq_ge20\n")
        for k, c in sorted(by.items()):
            n = c["n"]
            o.write("\t".join(str(v) for v in [k, n, c["same_dir"], round(100 * c["same_dir"] / n, 2),
                                                c["le500"], c["le1000"], c["le2000"],
                                                c["same_dir_le1000"], c["mq_le1"], c["mq_ge20"]]) + "\n")


if __name__ == "__main__":
    main()
