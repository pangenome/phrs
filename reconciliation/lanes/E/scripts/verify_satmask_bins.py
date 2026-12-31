#!/usr/bin/env python3
"""Verify the satellite contact-bin mask in satmask/contact_sat*_origphr and contact_sat*_maskedphr_v3.

For every PHR-pair row of each masked table, recompute from satmask/mask/sat.chrom.bed and the
PHR intervals (mouse.telo_trimmed.p95.id95.fa.gz.fai) the number of 20/50-kb bins in each PHR
whose satellite overlap fraction is >= threshold, and the number of remaining bin pairs.
Compare with the columns bins_a_sat, bins_b_sat and hic_bins written by seqlevel_masked.py.
Writes tables/satmask_bincheck.tsv.
"""
import collections, csv, glob, os, re, sys

M = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T"
HAP = {"1": "_PATERNAL", "2": "_MATERNAL"}


def load_sizes(path):
    return {l.split()[0]: int(l.split()[1]) for l in open(path)}


def load_merged_bed(path):
    iv = collections.defaultdict(list)
    for l in open(path):
        c, s, e = l.split()[:3]; iv[c].append((int(s), int(e)))
    out = {}
    for c, v in iv.items():
        v.sort(); m = []
        for s, e in v:
            if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        out[c] = m
    return out


def phr_region(name):
    m = re.match(r"^([^#]+)#(\d+)#(chr\w+?)_([pq])arm:(\d+)-(\d+)(?::(\d+)-(\d+))?$", name)
    if not m: raise ValueError(name)
    sample, hap, chrname, arm, fs, fe, ss, se = m.groups()
    cc = f"{chrname}{HAP[hap]}"
    fs = int(fs); ss = int(ss); se = int(se)
    return cc, fs + ss - 1, fs + se - 1


def bin_sat(region, sizes, satm, res, thr):
    cc, s, e = region; clen = sizes[cc]
    s0 = max(0, s - 1); e0 = min(clen, e)
    b0 = s0 // res; b1 = (e0 - 1) // res
    ivs = satm.get(cc, []); nsat = 0
    for b in range(b0, b1 + 1):
        bs = b * res; be = min(clen, (b + 1) * res); cov = 0
        for x, y in ivs:
            if y <= bs: continue
            if x >= be: break
            cov += max(0, min(y, be) - max(x, bs))
        if cov / (be - bs) >= thr: nsat += 1
    return b1 - b0 + 1, nsat


def main():
    sizes = load_sizes(f"{M}/HiC/hicpro/chrom.sizes")
    satm = load_merged_bed(f"{M}/satmask/mask/sat.chrom.bed")
    checks = [
        ("sat0.25 origphr", f"{M}/satmask/contact_sat025_origphr", 20000, 0.25),
        ("sat0.50 origphr", f"{M}/satmask/contact_sat_origphr", 20000, 0.50),
        ("sat0.90 origphr", f"{M}/satmask/contact_sat090_origphr", 20000, 0.90),
        ("sat0.25 maskedphr_v3", f"{M}/satmask/contact_sat025_maskedphr_v3", 20000, 0.25),
        ("sat0.50 maskedphr_v3", f"{M}/satmask/contact_sat050_maskedphr_v3", 20000, 0.50),
        ("sat0.90 maskedphr_v3", f"{M}/satmask/contact_sat090_maskedphr_v3", 20000, 0.90),
    ]
    # add 50 kb for origphr 0.50 and maskedphr_v3 0.50
    for st in ("leptotene", "zygotene", "pachytene", "diplotene"):
        checks.append((f"sat0.50 origphr 50kb {st}", f"{M}/satmask/contact_sat_origphr", 50000, 0.50))
    rows = []
    for label, d, res, thr in checks:
        files = sorted(glob.glob(f"{d}/mouse_*_phr_{res}bp_seqlevel.tsv"))
        if label.endswith(("leptotene", "zygotene", "pachytene", "diplotene")):
            st = label.split()[-1]
            files = [f for f in files if f"/mouse_{st}_phr_" in f]
        nrow = 0; bad_hic = 0; bad_sat = 0; total_bins = 0
        for f in files:
            for r in csv.DictReader(open(f), delimiter="\t"):
                nrow += 1
                ra = phr_region(r["seq_a"]); rb = phr_region(r["seq_b"])
                na, sa = bin_sat(ra, sizes, satm, res, thr)
                nb, sb = bin_sat(rb, sizes, satm, res, thr)
                if int(r["hic_bins"]) != (na - sa) * (nb - sb): bad_hic += 1
                if int(r["bins_a_sat"]) != sa or int(r["bins_b_sat"]) != sb: bad_sat += 1
                total_bins += int(r["hic_bins"])
        rows.append(dict(check=label, tables=len(files), rows=nrow, bad_hic_bins=bad_hic,
                         bad_bins_a_b_sat=bad_sat, remaining_bin_pairs_sum=total_bins))
        print(label, "tables", len(files), "rows", nrow, "bad_hic", bad_hic, "bad_sat", bad_sat)
    with open("tables/satmask_bincheck.tsv", "w") as o:
        cols = list(rows[0].keys())
        o.write("\t".join(cols) + "\n")
        for r in rows: o.write("\t".join(str(r[c]) for c in cols) + "\n")


if __name__ == "__main__":
    main()
