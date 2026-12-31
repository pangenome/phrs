#!/usr/bin/env python3
"""Round 2, task 1: six-genome arm-pair contact counts in the PHR-adjacent windows (0-100, 100-600,
600-1000 kb from the PHR edge) from the realigned read-level places tables, by margin threshold.

Inputs (read-only):
  /moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/realdist/neighbours/{G}.places.tsv.gz
  /moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/flank_bridge/data_fb/{G}.windows.tsv
  /moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/flank_bridge/data_fb/armsets_phrflank.tsv
  /home/erikg/phrs/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv

The places tables contain read pairs with both mates in the 1 Mb PHR-proximal window, own edits <= 10,
and other_a/other_b = minimal extra edits of each mate on another chromosome (9 = none within 8);
margin = min(other_a, other_b).  Counts are raw contact pairs.  Arm pairs are restricted to arms in the
final33 similarity matrix with different chromosome base names; X-Y homolog pairs are flagged.

Outputs:
  r2_tables/armpair_counts_six.tsv
  r2_tables/armpair_counts_summary.tsv
"""
import collections, csv, gzip, itertools, os, re, sys
import numpy as np

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
FB = f"{SIM}/flank_bridge"
OUT = f"{REPO}/reconciliation/lanes/C/r2_tables"
os.makedirs(OUT, exist_ok=True)

GENOMES = ("CHM13", "HG002", "HG00658", "NA19036", "HG02148", "HG02559")
DIST = f"{REPO}/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv"
rowsd = list(csv.reader(open(DIST), delimiter="\t"))
cols = [c for c in rowsd[0] if c]
D = {(x[0], c): float(v) for x in rowsd[1:] for c, v in zip(cols, x[1:])}
ARMS = sorted({x[0] for x in rowsd[1:]})
sim_of = lambda a, b: 1.0 - D[(a, b)]
base_chrom = lambda a: a.rsplit("_", 1)[0]

EXM = collections.defaultdict(set)
for x in csv.DictReader(open(f"{FB}/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1":
        EXM[x["genome"]].add(x["arm"])

def arm_of_end(e):
    m = re.match(r"^(chr[0-9XYM]+)", e)
    return m.group(1) + e[-2:]

BANDS = (("0-100", 0, 100000), ("100-600", 100000, 600000), ("600-1000", 600000, 1000000))

def armset_of(arms, G, armset):
    ex = EXM[G]
    acro = {"chr13_p", "chr14_p", "chr15_p", "chr21_p", "chr22_p"}
    out = [a for a in arms if a in ARMS]
    if armset == 1:
        out = [a for a in out if a not in acro]
    elif armset == 2:
        out = [a for a in out if a not in acro and base_chrom(a) not in ("chrX", "chrY")]
    elif armset == 3:
        out = [a for a in out if a not in ex]
    return out

rows_out = []
summary = []

for G in GENOMES:
    W = list(csv.DictReader(open(f"{FB}/data_fb/{G}.windows.tsv"), delimiter="\t"))
    ends = collections.Counter()  # arm -> distinct end labels
    for w in W:
        ends[arm_of_end(w["end"])] += 1
    # counts[(band, arm_a, arm_b)] -> Counter of margins
    cnt = collections.defaultdict(collections.Counter)
    n_rows = 0
    plf = f"{SIM}/realdist/neighbours/{G}.places.tsv.gz"
    for x in csv.DictReader(gzip.open(plf, "rt"), delimiter="\t"):
        n_rows += 1
        ea, eb = x["end_a"], x["end_b"]
        a, b = arm_of_end(ea), arm_of_end(eb)
        if a == b or base_chrom(a) == base_chrom(b):
            continue
        if a not in ARMS or b not in ARMS:
            continue
        da, db = int(x["distance_a"]), int(x["distance_b"])
        band = None
        for nm, lo, hi in BANDS:
            if lo <= da < hi and lo <= db < hi:
                band = nm
                break
        if band is None:
            continue
        oa, ob = x["other_a"], x["other_b"]
        if oa in ("NA", "", None) or ob in ("NA", "", None):
            mg = -1
        else:
            mg = min(int(oa), int(ob))
        k = (band,) + tuple(sorted((a, b)))
        cnt[k][mg] += 1
        cnt[k]["total"] += 1

    for armset in (0, 1, 2, 3):
        arms = armset_of(sorted(ends), G, armset)
        ai = {a: i for i, a in enumerate(arms)}
        pairs = [(a, b) for a, b in itertools.combinations(arms, 2)
                 if base_chrom(a) != base_chrom(b) and (a, b) in D]
        for nm, _, _ in BANDS:
            for a, b in pairs:
                c = cnt.get((nm,) + tuple(sorted((a, b))), collections.Counter())
                tot = c.get("total", 0)
                m1 = sum(v for m, v in c.items() if m not in ("total", -1) and m >= 1)
                m2 = sum(v for m, v in c.items() if m not in ("total", -1) and m >= 2)
                m3 = sum(v for m, v in c.items() if m not in ("total", -1) and m >= 3)
                m9 = sum(v for m, v in c.items() if m not in ("total", -1) and m >= 9)
                rows_out.append(dict(genome=G, armset=armset, band=nm, arm_a=a, arm_b=b,
                                     similarity=f"{sim_of(a, b):.9g}",
                                     n_ends_a=ends.get(a, 0), n_ends_b=ends.get(b, 0),
                                     raw=tot, m1=m1, m2=m2, m3=m3, m9=m9,
                                     xy_homolog=int(base_chrom(a) == "chrX" and base_chrom(b) == "chrY")))
    print("loaded", G, n_rows, "places rows; arms", len(ends), flush=True)

with open(f"{OUT}/armpair_counts_six.tsv", "w") as o:
    H = ["genome", "armset", "band", "arm_a", "arm_b", "similarity", "n_ends_a", "n_ends_b",
         "raw", "m1", "m2", "m3", "m9", "xy_homolog"]
    o.write("\t".join(H) + "\n")
    for r in rows_out:
        o.write("\t".join(str(r[h]) for h in H) + "\n")

# summary by genome/armset/band/class and margin
for G in GENOMES:
    for armset in (0, 1, 2, 3):
        for nm, _, _ in BANDS:
            sub = [r for r in rows_out if r["genome"] == G and r["armset"] == armset and r["band"] == nm]
            if not sub:
                continue
            sims = np.array([float(r["similarity"]) for r in sub])
            pos = sims[sims > 0]
            if len(pos):
                q2, q3 = np.quantile(pos, [.5, .75])
            else:
                q2 = q3 = 0.0
            for cls, sel in (("low", sims <= q2), ("third", (sims > q2) & (sims <= q3)),
                             ("top", sims > q3), ("ALL", np.ones(len(sims), bool))):
                s = [r for r, k in zip(sub, sel) if k]
                summary.append(dict(genome=G, armset=armset, band=nm, cls=cls,
                                    n_pairs=len(s), q2=f"{q2:.6g}", q3=f"{q3:.6g}",
                                    raw=sum(r["raw"] for r in s),
                                    m1=sum(r["m1"] for r in s),
                                    m2=sum(r["m2"] for r in s),
                                    m3=sum(r["m3"] for r in s),
                                    m9=sum(r["m9"] for r in s)))
with open(f"{OUT}/armpair_counts_summary.tsv", "w") as o:
    H = list(summary[0].keys()); o.write("\t".join(H) + "\n")
    for r in summary:
        o.write("\t".join(str(r[h]) for h in H) + "\n")
print("wrote", f"{OUT}/armpair_counts_six.tsv", len(rows_out), "rows")
print(open(f"{OUT}/armpair_counts_summary.tsv").read()[:3000])
