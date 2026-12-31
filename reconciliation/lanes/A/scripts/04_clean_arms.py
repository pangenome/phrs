#!/usr/bin/env python3
"""Lane A step 3b: independently recompute the clean-flank arm list from the 5 Mb PHR call.

For each of the six Hi-C genomes, every chromosome end of the 100 kb flank analysis
(data_fb/<G>.windows.tsv, edge = inner boundary of the 500 kb PHR call) is compared with the
PHR of the 5 Mb call (flank5mb/sat5mb/full5mb48/F001full.f773342.all18794.calls.tsv).
The exact 100 kb flank window is reconstructed from edge and chrom.sizes, and its overlap
with the 5 Mb PHR interval gives the per-end percentage.  Arms whose every end is 100% PHR
are the excluded ("clean") arms of data/audit_sources/flank_bridge/armsets_phrflank.tsv.
"""
import collections, csv, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
OUTDIR = os.path.join(LANE, "tables")
MOOSE = "/moosefs/guarracino/HPRCv2/PHR_III"
REPO = "/home/erikg/phrs"
GEN = ("CHM13", "HG002", "HG00658", "NA19036", "HG02148", "HG02559")
CALLS = f"{MOOSE}/flank5mb/sat5mb/full5mb48/F001full.f773342.all18794.calls.tsv"


def base_arm(e):
    m = re.match(r"chr[0-9XYM]+", e)
    c = m.group(0) if m else e
    return f"{c}_{e[-1]}"


def main():
    calls = collections.defaultdict(list)
    with open(CALLS) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            # seq = SAMPLE#HAP#contig:start-end_chrN_Xarm
            seq = r["seq"]
            sample = seq.split("#", 1)[0]
            calls[sample].append(r)
    rows = []
    for G in GEN:
        ren = dict(l.rstrip("\n").split("\t")[:2] for l in open(f"{MOOSE}/HiC/{G}/contig_rename.tsv"))
        sizes = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{MOOSE}/HiC/{G}/chrom.sizes")}
        # index calls by (renamed chrom, pq)
        idx = {}
        for r in calls[G]:
            seq = r["seq"]
            prefix = seq.split(":", 1)[0]
            rc = ren.get(prefix)
            if rc is None:
                continue
            pq = "p" if r["arm"] == "parm" else "q"
            idx[(rc, pq)] = r
        W = list(csv.DictReader(open(f"{MOOSE}/simhic_final33/flank_bridge/data_fb/{G}.windows.tsv"), delimiter="\t"))
        per_arm = collections.defaultdict(list)
        for w in W:
            e = int(w["edge"]); c = w["chrom"]; pq = w["arm"]
            lo, hi = (max(e - 100000, 0), e) if pq == "q" else (e, min(e + 100000, sizes[c]))
            r = idx.get((c, pq))
            pct = 0.0
            if r is not None and r["region_start"] not in (".", ""):
                m = re.search(r":(\d+)-(\d+)", r["seq"])
                s = int(m.group(1))
                ps = s + int(r["region_start"]); pe = s + int(r["region_end"])
                ov = max(0, min(hi, pe) - max(lo, ps))
                pct = 100.0 * ov / (hi - lo)
            per_arm[base_arm(w["end"])].append((w["end"], pct))
        for arm in sorted(per_arm):
            vals = per_arm[arm]
            rnd = [(e, int(round(p))) for e, p in vals]
            cov = max(p for _, p in rnd)
            excl = 1 if all(p >= 100 for _, p in rnd) else 0
            rows.append(dict(genome=G, arm=arm, excluded_100pct=excl, cov_pct=cov, n_ends=len(vals),
                             ends=",".join(f"{e}:{p}%" for e, p in rnd),
                             raw_ends=",".join(f"{e}:{p:.4g}%" for e, p in vals)))
    # compare with the published armsets table
    pub = {(r["genome"], r["arm"]): r for r in
           csv.DictReader(open(f"{REPO}/data/audit_sources/flank_bridge/armsets_phrflank.tsv"), delimiter="\t")}
    mine = {(r["genome"], r["arm"]): r for r in rows}
    diffs = []
    for k in sorted(set(pub) | set(mine)):
        p = pub.get(k); m = mine.get(k)
        if p is None or m is None:
            diffs.append((k, "missing", p, m)); continue
        if int(p["excluded_100pct"]) != m["excluded_100pct"] or int(p["cov_pct"]) != m["cov_pct"] \
                or int(p["n_ends"]) != m["n_ends"] or p["ends"] != m["ends"]:
            diffs.append((k, p["excluded_100pct"], p["cov_pct"], p["n_ends"], p["ends"],
                          m["excluded_100pct"], m["cov_pct"], m["n_ends"], m["ends"]))
    print("genome arms recomputed:", len(rows), "published:", len(pub), "diffs:", len(diffs))
    for d in diffs[:40]:
        print("DIFF", d)
    hdr = ["genome", "arm", "excluded_100pct", "cov_pct", "n_ends", "ends", "raw_ends"]
    with open(f"{OUTDIR}/clean_arms_check.tsv", "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in hdr) + "\n")
    # clean arm lists
    for G in GEN:
        clean = sorted(r["arm"] for r in rows if r["genome"] == G and r["excluded_100pct"] == 1)
        part = sorted((r["arm"], r["cov_pct"]) for r in rows if r["genome"] == G and 0 < r["cov_pct"] < 100)
        print(G, "excluded:", " ".join(clean), "| partial:", part)


if __name__ == "__main__":
    main()
