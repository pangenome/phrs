#!/usr/bin/env python3
"""Join the whole-genome genome_edits results for the regenerated step2b simulated reads and compute
the flank-style alternative-placement margin (other_a, other_b, min = margin), then aggregate the
simulated margin-filtered arm-pair counts and compare their margin distribution with the real
clean-arm flank contacts (neighbours places tables).

The definition follows neighbour_contacts.py table / places:
  other_a/b = min over chromosomes other than the monomer's own chromosome of max(d(other chrom) - own edits, 0),
              9 when no other chromosome has a place within own edits + 8;
  margin = min(other_a, other_b).

Outputs in r2_tables/:
  sim_contact_margins.tsv
  sim_margin_distribution.tsv
  sim_margin_armpair.tsv
  real_vs_sim_margin.tsv
"""
import collections, csv, gzip, os, re, sys
import numpy as np

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
FB = f"{SIM}/flank_bridge"
L = f"{REPO}/reconciliation/lanes/C"
OUT = f"{L}/r2_tables"
TMP = f"{L}/tmp"

base_of = lambda c: re.match(r"^(chr[0-9XYM]+)", c).group(1)
arm_of_end = lambda e: re.match(r"^(chr[0-9XYM]+)", e).group(1) + e[-2:]

# ---------- parse genome_edits outputs ----------
def load_edits(G):
    D = collections.defaultdict(dict)
    p = f"{TMP}/sim_edits_{G}.tsv"
    for l in open(p):
        f = l.rstrip("\n").split("\t")
        if len(f) < 4: continue
        i, c, d = int(f[0]), base_of(f[1]), int(f[2])
        old = D[i].get(c)
        if old is None or d < old: D[i][c] = d
    return D

# mate ids: monomer G|seed|read|a -> (id, own, own_base)
MID = {}
for G in ("CHM13", "HG002"):
    for r in csv.DictReader(open(f"{TMP}/sim_mate_ids_{G}.tsv"), delimiter="\t"):
        MID[r["monomer"]] = (int(r["id"]), int(r["own"]), r["base_chrom"])
ED = {G: load_edits(G) for G in ("CHM13", "HG002")}

# ---------- compute margins per simulated contact ----------
universe = list(csv.DictReader(open(f"{OUT}/sim_contact_universe.tsv"), delimiter="\t"))
rows = []
for x in universe:
    G = x["genome"]
    outs = []
    for tag, own, chrom in (("a", int(x["edits_a"]), x["chrom_a"]), ("b", int(x["edits_b"]), x["chrom_b"])):
        i, e, ob = MID[f"{G}|{x['seed']}|{x['read']}|{tag}"]
        ownb = base_of(chrom)
        D = ED[G][i]
        cand = [max(d - e, 0) for c, d in D.items() if c != ownb]
        other = min(cand) if cand else 9
        outs.append(other)
    mg = min(outs)
    rows.append(dict(**x, other_a=outs[0], other_b=outs[1], margin=mg))

with open(f"{OUT}/sim_contact_margins.tsv", "w") as o:
    H = ["genome", "seed", "read", "arm_a", "arm_b", "end_a", "end_b",
         "edits_a", "edits_b", "mapq_a", "mapq_b", "other_a", "other_b", "margin"]
    o.write("\t".join(H) + "\n")
    for r in rows:
        o.write("\t".join(str(r[h]) for h in H) + "\n")

# ---------- similarity class cuts (Lane C convention, clean arms, 0-100 kb) ----------
# use the six-genome counts table cuts per genome (armset 3, 0-100); fall back to q2,q3 from similarity
cuts = {}
for G in ("CHM13", "HG002"):
    sims = [float(r["similarity"]) for r in csv.DictReader(open(f"{OUT}/armpair_counts_six.tsv"), delimiter="\t")
            if r["genome"] == G and r["armset"] == "3" and r["band"] == "0-100"]
    pos = np.array([s for s in sims if s > 0])
    cuts[G] = tuple(np.quantile(pos, [.5, .75]))
def cls(G, s):
    q2, q3 = cuts[G]
    return "top" if s > q3 else "third" if s > q2 else "low"

# similarity lookup: all clean-arm 0-100 kb pairs, same rounded similarity as the counts table
SIMV = {}
for r in csv.DictReader(open(f"{OUT}/armpair_counts_six.tsv"), delimiter="	"):
    if r["armset"] == "3" and r["band"] == "0-100":
        SIMV[(r["arm_a"], r["arm_b"])] = float(r["similarity"])
def sim_of(a, b):
    return SIMV.get((a, b), SIMV.get((b, a), np.nan))

# ---------- distribution summaries ----------
dist = collections.defaultdict(collections.Counter)
ndist = collections.Counter()
for r in rows:
    G = r["genome"]
    k = (G, "ALL")
    dist[k][int(r["margin"])] += 1
    ndist[k] += 1
    s = sim_of(r["arm_a"], r["arm_b"])
    if not np.isnan(s):
        c = cls(G, s)
        dist[(G, c)][int(r["margin"])] += 1
        ndist[(G, c)] += 1
    key = tuple(sorted((r["arm_a"], r["arm_b"])))
    if key in {("chr10_q", "chr4_q"), ("chr1_p", "chr8_p"), ("chr12_q", "chr4_p")}:
        dist[(G, "pair:" + "-".join(key))][int(r["margin"])] += 1
        ndist[(G, "pair:" + "-".join(key))] += 1

summ = []
for (G, stratum), c in sorted(dist.items()):
    n = ndist[(G, stratum)]
    summ.append(dict(genome=G, stratum=stratum, n=n,
                     m0=sum(v for m, v in c.items() if m >= 0),
                     m1=sum(v for m, v in c.items() if m >= 1),
                     m2=sum(v for m, v in c.items() if m >= 2),
                     m3=sum(v for m, v in c.items() if m >= 3),
                     m9=sum(v for m, v in c.items() if m >= 9),
                     m0_only=c.get(0, 0)))
with open(f"{OUT}/sim_margin_distribution.tsv", "w") as o:
    H = list(summ[0].keys()); o.write("\t".join(H) + "\n")
    for r in summ: o.write("\t".join(str(r[h]) for h in H) + "\n")

# ---------- arm-pair counts of the simulated universe by seed and margin ----------
ap = collections.defaultdict(collections.Counter)
for r in rows:
    G = r["genome"]; key = (G, r["seed"]) + tuple(sorted((r["arm_a"], r["arm_b"])))
    mg = int(r["margin"])
    ap[key]["m0"] += 1
    for t in (1, 2, 3, 9):
        if mg >= t: ap[key][f"m{t}"] += 1
    ap[key]["all"] += 1

aprows = []
for G in ("CHM13", "HG002"):
    for seed in ("301", "302", "303"):
        pairs = sorted({(r["arm_a"], r["arm_b"]) for r in rows
                        if r["genome"] == G and r["seed"] == seed})
        # include every clean arm pair from the six-genome table for this genome (zeros included)
        allpairs = sorted({(r["arm_a"], r["arm_b"]) for r in csv.DictReader(open(f"{OUT}/armpair_counts_six.tsv"), delimiter="\t")
                           if r["genome"] == G and r["armset"] == "3" and r["band"] == "0-100"})
        for a, b in allpairs:
            c = ap.get((G, seed, a, b), collections.Counter())
            aprows.append(dict(genome=G, seed=seed, arm_a=a, arm_b=b,
                               similarity=f"{sim_of(a, b):.9g}",
                               n_m0=c.get("m0", 0), n_m1=c.get("m1", 0),
                               n_m2=c.get("m2", 0), n_m3=c.get("m3", 0), n_m9=c.get("m9", 0)))
with open(f"{OUT}/sim_margin_armpair.tsv", "w") as o:
    H = list(aprows[0].keys()); o.write("\t".join(H) + "\n")
    for r in aprows: o.write("\t".join(str(r[h]) for h in H) + "\n")

# ---------- real comparison: places exact clean-arm rows ----------
exm = collections.defaultdict(set)
for x in csv.DictReader(open(f"{FB}/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1": exm[x["genome"]].add(x["arm"])
real_rows = []
for G in ("CHM13", "HG002"):
    for x in csv.DictReader(gzip.open(f"{SIM}/realdist/neighbours/{G}.places.tsv.gz", "rt"), delimiter="\t"):
        ea, eb = x["end_a"], x["end_b"]
        a, b = arm_of_end(ea), arm_of_end(eb)
        if a == b or base_of(a) == base_of(b): continue
        if a in exm[G] or b in exm[G]: continue
        da, db = int(x["distance_a"]), int(x["distance_b"])
        if not (da < 100000 and db < 100000): continue
        mg = min(int(x["other_a"]), int(x["other_b"]))
        real_rows.append(dict(genome=G, arm_a=a, arm_b=b, margin=mg))

rdist = collections.defaultdict(collections.Counter); rn = collections.Counter()
for r in real_rows:
    G = r["genome"]
    rdist[(G, "ALL")][r["margin"]] += 1; rn[(G, "ALL")] += 1
    s = sim_of(r["arm_a"], r["arm_b"])
    if not np.isnan(s):
        c = cls(G, s)
        rdist[(G, c)][r["margin"]] += 1; rn[(G, c)] += 1
    key = tuple(sorted((r["arm_a"], r["arm_b"])))
    if key in {("chr10_q", "chr4_q"), ("chr1_p", "chr8_p"), ("chr12_q", "chr4_p")}:
        rdist[(G, "pair:" + "-".join(key))][r["margin"]] += 1
        rn[(G, "pair:" + "-".join(key))] += 1

comp = []
for G in ("CHM13", "HG002"):
    strata = sorted({k[1] for k in dist if k[0] == G} | {k[1] for k in rdist if k[0] == G})
    for st in strata:
        sr = [r for r in summ if r["genome"] == G and r["stratum"] == st]
        c = rdist.get((G, st), collections.Counter()); n = rn.get((G, st), 0)
        if not sr and n == 0: continue
        rr = sr[0] if sr else dict(n=0, m0=0, m1=0, m2=0, m3=0, m9=0)
        comp.append(dict(genome=G, stratum=st,
                         sim_n=rr["n"], sim_m0=rr["m0"], sim_m1=rr["m1"], sim_m2=rr["m2"], sim_m3=rr["m3"], sim_m9=rr["m9"],
                         real_n=n, real_m0=sum(v for m, v in c.items() if m >= 0),
                         real_m1=sum(v for m, v in c.items() if m >= 1),
                         real_m2=sum(v for m, v in c.items() if m >= 2),
                         real_m3=sum(v for m, v in c.items() if m >= 3),
                         real_m9=sum(v for m, v in c.items() if m >= 9)))
with open(f"{OUT}/real_vs_sim_margin.tsv", "w") as o:
    H = list(comp[0].keys()); o.write("\t".join(H) + "\n")
    for r in comp: o.write("\t".join(str(r[h]) for h in H) + "\n")

print(open(f"{OUT}/real_vs_sim_margin.tsv").read())
