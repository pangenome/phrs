#!/usr/bin/env python3
"""Select simulated step2b contacts whose two assigned mates lie in the exact 100 kb flank windows of
clean arms on different chromosomes, for seeds used in the whole-genome-alternative check.

For each genome/seed and every sim.allValidPairs line:
  - assign each mate to the exact flank window (edge-100kb..edge for q, edge..edge+100kb for p)
  - keep pairs with both mates assigned (different chromosomes), both on clean arms (armsets_phrflank
    excluded_100pct == 0), and the contact false or true according to the truth in the read name;
outputs one line per selected contact with read name, assigned end pair, truth end pair, MAPQ, and the
exact-window flank coordinates.  The read names are written to tmp/sel_{G}_{seed}.txt for deterministic
replay by scripts/r2_sim_select.py.
"""
import collections, csv, itertools, os, sys
import numpy as np

REPO = "/home/erikg/phrs"
SIM = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
FB = f"{SIM}/flank_bridge"
OUT = f"{REPO}/reconciliation/lanes/C/r2_tables"
TMP = f"{REPO}/reconciliation/lanes/C/tmp"
os.makedirs(OUT, exist_ok=True); os.makedirs(TMP, exist_ok=True)
SEEDS = sys.argv[1:] or ["301", "302", "303"]

EXM = collections.defaultdict(set)
for x in csv.DictReader(open(f"{FB}/data_fb/armsets_phrflank.tsv"), delimiter="\t"):
    if x["excluded_100pct"] == "1": EXM[x["genome"]].add(x["arm"])

def build(G):
    W = list(csv.DictReader(open(f"{FB}/data_fb/{G}.windows.tsv"), delimiter="\t"))
    W = [w for w in W if w["end"].replace("_MATERNAL", "").replace("_PATERNAL", "") not in EXM[G]]
    flank = collections.defaultdict(list)
    for w in W:
        e = int(w["edge"]); q = w["arm"] == "q"
        lo, hi = (max(e - 100000, 0), e) if q else (e, e + 100000)
        arm = w["end"].replace("_MATERNAL", "").replace("_PATERNAL", "")
        flank[w["chrom"]].append((lo, hi, w["end"], arm))
    dom = collections.defaultdict(list)
    for x in csv.DictReader(open(f"{SIM}/{G.lower()}_null.domains.tsv"), delimiter="\t"):
        c = x["chrom"]
        for k in ("phr", "flank"):
            dom[c].append((int(x[k + "_start"]), int(x[k + "_end"]), x["end"]))
    def true_end(c, p):
        for s, e, nm in dom[c]:
            if s <= p < e: return nm
        return "."
    def find(c, p):
        for lo, hi, end, arm in flank.get(c, []):
            if lo <= p < hi: return end, arm
        return None
    return flank, true_end, find

rows = []
for G in ("CHM13", "HG002"):
    flank, true_end, find = build(G)
    for SD in SEEDS:
        avp = f"{SIM}/flank_bridge/step2b/{G}.{SD}/sim.allValidPairs"
        names = []
        for l in open(avp):
            x = l.rstrip("\n").split("\t")
            if len(x) < 12: continue
            c1, p1, c2, p2 = x[1], int(x[2]), x[4], int(x[5])
            if c1.rsplit("_", 1)[0] == c2.rsplit("_", 1)[0]: continue
            w1 = find(c1, p1); w2 = find(c2, p2)
            if w1 is None or w2 is None: continue
            e1, a1 = w1; e2, a2 = w2
            if a1 == a2 or a1.rsplit("_", 1)[0] == a2.rsplit("_", 1)[0]: continue
            t = x[0].split(":")
            te1 = true_end(t[1], int(t[2])) if len(t) >= 7 else "."
            te2 = true_end(t[4], int(t[5])) if len(t) >= 7 else "."
            truth = "true" if ((e1 == te1 and e2 == te2) or (e1 == te2 and e2 == te1)) else "false"
            try: mq = min(int(x[10]), int(x[11]))
            except ValueError: mq = 0
            rows.append(dict(genome=G, seed=SD, read=x[0], end_a=e1, end_b=e2,
                             arm_a=a1, arm_b=a2, truth=truth, mapq=mq,
                             pos_a=p1, pos_b=p2))
            names.append(x[0])
        with open(f"{TMP}/sel_{G}_{SD}.txt", "w") as o:
            o.write("\n".join(names) + ("\n" if names else ""))
        print(G, SD, "selected", len(names), flush=True)

with open(f"{OUT}/sim_selected_contacts.tsv", "w") as o:
    H = ["genome", "seed", "read", "end_a", "end_b", "arm_a", "arm_b", "truth", "mapq", "pos_a", "pos_b"]
    o.write("\t".join(H) + "\n")
    for r in rows:
        o.write("\t".join(str(r[h]) for h in H) + "\n")
print("wrote", len(rows), "selected contacts")
