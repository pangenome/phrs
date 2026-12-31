#!/usr/bin/env python3
"""Diploid mouse PHR intervals and 20-kb satellite-bin masks for round 2.

Parses the 49 PHR sequences (mouse.telo_trimmed.p95.id95.fa.gz.fai), maps each to
its diploid cooler chromosome (B6->*_PATERNAL, CAST->*_MATERNAL), and computes
satellite coverage of every 20-kb bin from satmask/mask/sat.chrom.bed so the
sat050-retained bins of every PHR sequence can be reproduced.  Cross-checks the
satellite bin counts against bins_a_sat/bins_b_sat in the published
contact_sat_origphr tables.

Outputs tables/r2_diploid_phr_intervals.tsv
"""
import collections, csv, os, re

M = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask"
ROOT = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T"
FAI = f"{ROOT}/subtelo_1Mb/mouse.telo_trimmed.p95.id95.fa.gz.fai"
SATBED = f"{M}/mask/sat.chrom.bed"
TAB = "tables"
RES = 20000


def parse_fai():
    out = []
    for l in open(FAI):
        name, length = l.rstrip("\n").split("\t")[:2]
        m = re.match(r"^(B6#1|CAST#2)#(chr[0-9XY]+)_(p|q)arm:(\d+)-(\d+):(\d+)-(\d+)$", name)
        if not m:
            raise SystemExit(f"cannot parse fai name {name}")
        sample, chrom, arm, fstart, fend, sstart, send = m.groups()
        chrname = chrom + ("_PATERNAL" if sample.startswith("B6") else "_MATERNAL")
        # allValidPairs positions are 1-based; 0-based half-open PHR interval in chromosome coords
        start0 = int(fstart) + int(sstart) - 2
        end0 = int(fstart) + int(send) - 1
        out.append(dict(seq=name, sample=sample, chrom=chrname, base_chrom=chrom,
                        arm=f"{chrom}_{arm}", blank_arm=arm,
                        flank_start1=int(fstart), flank_end1=int(fend),
                        sub_start1=int(sstart), sub_end1=int(send),
                        phr_start0=start0, phr_end0=end0, phr_len=int(length)))
    return out


def sat_bins():
    iv = collections.defaultdict(list)
    for l in open(SATBED):
        c, s, e = l.split()[:3]; iv[c].append((int(s), int(e)))
    sizes = {l.split()[0]: int(l.split()[1]) for l in
             open("/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/HiC/hicpro/chrom.sizes")}
    out = {}
    for c, size in sizes.items():
        nb = (size + RES - 1) // RES
        cov = [0] * nb
        for s, e in iv.get(c, ()):
            b0 = s // RES; b1 = min(nb - 1, (e - 1) // RES)
            for b in range(b0, b1 + 1):
                bs, be = b * RES, min(size, (b + 1) * RES)
                cov[b] += max(0, min(e, be) - max(s, bs))
        # fraction uses full bin length (as seqlevel_masked.py: cov/(end-start))
        frac = []
        for b in range(nb):
            bs, be = b * RES, min(size, (b + 1) * RES)
            frac.append(cov[b] / (be - bs) if be > bs else 0.0)
        out[c] = frac
    return out


def main():
    os.makedirs(TAB, exist_ok=True)
    phr = parse_fai()
    frac = sat_bins()
    # published satellite counts for cross-check
    pub = {}
    f = f"{M}/contact_sat_origphr/mouse_leptotene_phr_20000bp_seqlevel.tsv"
    for r in csv.DictReader(open(f), delimiter="\t"):
        for side in ("a", "b"):
            pub[r[f"seq_{side}"]] = (r[f"bins_{side}_sat"], r["hic_bins"])
    rows = []
    for p in phr:
        fr = frac[p["chrom"]]
        b0 = p["phr_start0"] // RES
        b1 = (p["phr_end0"] - 1) // RES
        bins = list(range(b0, b1 + 1))
        s50 = [b for b in bins if fr[b] >= 0.50]
        s25 = [b for b in bins if fr[b] >= 0.25]
        s90 = [b for b in bins if fr[b] >= 0.90]
        p["bins_20k"] = len(bins)
        p["bins_sat25"] = len(s25)
        p["bins_sat50"] = len(s50)
        p["bins_sat90"] = len(s90)
        p["bins_keep50"] = len(bins) - len(s50)
        p["bin0"] = b0
        p["bin1"] = b1
        if p["seq"] in pub:
            p["pub_bins_sat50"] = int(pub[p["seq"]][0])
        else:
            p["pub_bins_sat50"] = ""
        rows.append(p)
    cols = ["seq", "sample", "chrom", "base_chrom", "arm", "blank_arm", "flank_start1", "flank_end1",
            "sub_start1", "sub_end1", "phr_start0", "phr_end0", "phr_len", "bin0", "bin1",
            "bins_20k", "bins_sat25", "bins_sat50", "bins_sat90", "bins_keep50", "pub_bins_sat50"]
    with open(f"{TAB}/r2_diploid_phr_intervals.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    mism = [r for r in rows if r["pub_bins_sat50"] != "" and int(r["pub_bins_sat50"]) != r["bins_sat50"]]
    missing = [r["seq"] for r in rows if r["pub_bins_sat50"] == ""]
    print("phr", len(rows), "with pub count", len(rows) - len(missing), "missing", len(missing))
    print("sat50 count mismatches", len(mism))
    for r in mism[:20]:
        print(" ", r["seq"], "ours", r["bins_sat50"], "pub", r["pub_bins_sat50"], "bins", r["bins_20k"])
    print("missing pub seqs (all bins masked in sat050 table):", len(missing))
    for s in missing: print(" ", s)


if __name__ == "__main__":
    main()
