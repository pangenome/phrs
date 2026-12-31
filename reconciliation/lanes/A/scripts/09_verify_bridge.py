#!/usr/bin/env python3
"""Lane A verification: compare the independent bridge tables with the stored series2 tables."""
import csv, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUTDIR = os.path.join(LANE, "tables")
MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
STORED = f"{MOOSE}/simhic_final33/flank_bridge/tables"
COUNTS = ("pairs_step", "pairs_weight", "n_arms", "n_pairs", "n_empty_pairs", "n_arms_no_contact")
FLOATS = ("rho", "p_perm", "boot_lo", "boot_hi", "BW_754")
TOL = 1e-5


def num(x):
    try:
        v = float(x)
    except ValueError:
        return float("nan")
    return v


def main():
    out = []
    for G in ("CHM13", "HG002"):
        for res in (50000, 20000, 10000):
            minef = f"{OUTDIR}/bridge_{G}_{res}.tsv"
            if not os.path.exists(minef):
                print("missing", minef); continue
            mine = {(r["armset"], r["step"]): r for r in csv.DictReader(open(minef), delimiter="\t")}
            for a in (0, 1, 2, 3):
                stf = f"{STORED}/series2_{G}_{res}_a{a}.tsv"
                if not os.path.exists(stf):
                    continue
                st = list(csv.DictReader(open(stf), delimiter="\t"))
                cbad = 0; fbad = {k: 0 for k in FLOATS}; maxd = {k: 0.0 for k in FLOATS}
                nandiff = {k: 0 for k in FLOATS}
                missing = 0
                for r in st:
                    k = (str(a), r["step"])
                    m = mine.get(k)
                    if m is None:
                        missing += 1; continue
                    for c in COUNTS:
                        if int(float(r[c])) != int(float(m[c])):
                            cbad += 1
                    for c in FLOATS:
                        v1, v2 = num(r[c]), num(m[c])
                        if math.isnan(v1) and math.isnan(v2):
                            continue
                        if math.isnan(v1) != math.isnan(v2):
                            nandiff[c] += 1
                            continue
                        d = abs(v1 - v2)
                        maxd[c] = max(maxd[c], d)
                        if math.isnan(d) or d > TOL:
                            fbad[c] += 1
                out.append(dict(genome=G, res=res, armset=a, n_stored=len(st), n_missing=missing,
                                count_mismatches=cbad,
                                **{f"n_diff_{c}": fbad[c] for c in FLOATS},
                                **{f"n_nan_mismatch_{c}": nandiff[c] for c in FLOATS},
                                **{f"max_diff_{c}": maxd[c] for c in FLOATS}))
                print(G, res, "a", a, f"rows {len(st)} count_mismatches {cbad}",
                      "maxdiff", {c: maxd[c] for c in FLOATS}, "n_diff", {c: fbad[c] for c in FLOATS})
    hdr = list(out[0].keys())
    with open(f"{OUTDIR}/bridge_vs_stored.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in out:
            f.write("\t".join(str(r[k]) for k in hdr) + "\n")


if __name__ == "__main__":
    main()
