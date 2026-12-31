#!/usr/bin/env python3
"""Extract balance weights from the real mcool at 10/20/50 kb for the bins overlapping the 100 kb flank
windows of CHM13 and HG002 (and check the 50 kb values against the flank_bridge data_fb weight table).

Run with the cooler-enabled interpreter:
  /moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 scripts/00_weights.py
Writes tables/weights_{G}_{r}.tsv.gz  (chrom, start, end, weight) for the window bins only.
"""
import collections, csv, gzip, os
import cooler

MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(LANE, "tables")


def chrom_size(G):
    p = f"{MOOSE}/HiC/{G}/chrom.sizes"
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(p)}


def main():
    for G in ("CHM13", "HG002"):
        W = list(csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/data_fb/{G}.windows.tsv"), delimiter="\t"))
        sizes = chrom_size(G)
        mc = f"{MOOSE}/HiC/{G}/hicpro_output/cool/{G}.mcool"
        for r in (50000, 20000, 10000):
            clr = cooler.Cooler(f"{mc}::/resolutions/{r}")
            b = clr.bins()[:]
            B = {(c, s): w for c, s, w in zip(b["chrom"], b["start"], b["weight"])}
            want = set()
            for w in W:
                e = int(w["edge"]); c = w["chrom"]; q = w["arm"] == "q"
                lo, hi = (max(e - 100000, 0), e) if q else (e, min(e + 100000, sizes[c]))
                bs = ((lo // r) * r, ((hi - 1) // r + 1) * r, r)
                for s in range(*bs):
                    if (c, s) in B:
                        want.add((c, s))
            rows = [(c, s, s + r, B[(c, s)]) for (c, s) in sorted(want)]
            out = f"{OUT}/weights_{G}_{r}.tsv.gz"
            with gzip.open(out, "wt") as f:
                f.write("chrom\tstart\tend\tweight\n")
                for c, s, e2, wv in rows:
                    f.write(f"{c}\t{s}\t{e2}\t{'' if wv != wv else format(float(wv), '.6g')}\n")
            print(G, r, len(rows), "window bins ->", out, flush=True)
            if r == 50000:
                # cross-check against the data_fb weight table (rounded to 6 decimals)
                em = f"{MOOSE}/simhic_final33/flank_bridge/data_fb/{G}_50000_bins.tsv.gz"
                F = {}
                for x in csv.DictReader(gzip.open(em, "rt"), delimiter="\t"):
                    F[(x["chrom"], int(x["start"]))] = x["weight"]
                bad = 0
                for (c, s), wv in B.items():
                    if (c, s) not in F:
                        continue
                    fv = float(F[(c, s)]) if F[(c, s)] not in ("", "nan") else float("nan")
                    if not ((fv != fv and wv != wv) or abs(fv - wv) < 1e-5):
                        bad += 1
                print(f"  data_fb 50000 cross-check: {len(F)} rows, mismatches {bad}", flush=True)


if __name__ == "__main__":
    main()
