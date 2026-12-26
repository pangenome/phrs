#!/usr/bin/env python3
"""Do true contacts between similar ends lie at independent places, as contact_true_ceiling.py assumes? Contacts that no single chromosome explains (3 or more extra edits, own edits at most 10): we align each piece to the end of the other one (at most 20% edits)
and compare the distance between the two pieces there with that of pieces of different reads: other contacts between the same two ends (below 1: true contacts join the same places of the two ends) and the contacts that this end explains (below 1: true contacts crowd at the telomere).
ARMS_TSV: columns arm_a, arm_b, mean_jaccard. Intervals: 2 standard errors, jackknife over the arms.
usage: contact_true_places.py NAME READS_TSV_GZ[,..] CHECK_TSV DOMAINS_TSV EXT_FASTA_GZ ARMS_TSV NPZ(contact_replaced_distance.py) OUT_TSV"""
import csv, gzip, re, sys, collections, os, time, numpy as np, edlib
from multiprocessing import Pool
name, reads, check, dom, fa, arms, npz, out = sys.argv[1:9]; log = lambda *m: print(time.strftime("[%H:%M:%S]"), *m, flush=True); arm = lambda e: re.sub("_MATERNAL|_PATERNAL", "", e); comp = str.maketrans("ACGTN", "TGCAN"); TH = [5000, 10000, 20000, 50000]
D = {d["end"]: d for d in csv.DictReader(open(dom), delimiter="\t")}; seq, k = {}, None
for l in gzip.open(fa, "rt"):
    if l[0] == ">": k = l[1:].split()[0]; seq[k] = []
    else: seq[k].append(l.strip().upper())
off = {e: (int(d["phr_start"]) - int(d["ext_start"]), int(d["phr_end"]) - int(d["ext_start"])) for e, d in D.items()}; E = {e: "".join(seq[f"{d['chrom']}:{int(d['ext_start']) + 1}-{d['ext_end']}"])[off[e][0]:off[e][1]] for e, d in D.items()}  # only the PHR
R = collections.defaultdict(list)
for f, p in enumerate(reads.split(",")):
    for x in csv.DictReader(gzip.open(p, "rt"), delimiter="\t"):
        if x["region"] == "PHR": R[f, x["read"]].append((x["end"], x["chrom"], (int(x["start"]) + int(x["stop"])) // 2, x["sequence"]))
P = [(r, x, y) for r, v in R.items() for i, x in enumerate(v) for y in v[i + 1:] if x[1] != y[1]]; C = []
for (r, x, y), c in zip(P, csv.DictReader(open(check), delimiter="\t"), strict=True):
    assert x[0] == c["end_a"] and y[0] == c["end_b"]
    if arm(x[0]) != arm(y[0]) and max(int(c["edits_a"]), int(c["edits_b"])) <= 10 and int(c["extra_edits"]) >= 3: C.append((r, x, y))
J = {frozenset((r["arm_a"], r["arm_b"])): float(r["mean_jaccard"]) for r in csv.DictReader(open(arms), delimiter="\t") if r["arm_a"] != r["arm_b"]}; q = np.quantile([v for v in J.values() if v > 0], [.5, .75])
def place(t):
    s, e = t; b = None; m = max(int(.2 * len(s)), 3)
    for z in (s, s.translate(comp)[::-1]):
        r = edlib.align(z, E[e], mode="HW", task="locations", k=m if b is None else b[0])
        if r["editDistance"] >= 0 and (b is None or r["editDistance"] < b[0]): i, j = r["locations"][len(r["locations"]) // 2]; b = (r["editDistance"], (i + j) // 2)
    return b[1] if b else -1
if __name__ == "__main__":
    T = sorted({(s, e) for _, x, y in C for s, e in ((y[3], x[0]), (x[3], y[0]))})
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 2))) as p: L = dict(zip(T, p.imap(place, T, chunksize=50)))
    z = np.load(npz); F = {}; sh, en = z["shuffled"], z["end"]
    for e in set(en): v = sh[en == e]; v = v[v >= 0]; F[e] = [(v > t).mean() for t in TH]
    G = collections.defaultdict(list); n = collections.Counter()
    for r, x, y in C:
        for a, b in ((x, y), (y, x)):  # both pieces on end a
            w = L[b[3], a[0]]; n["placed on the other end" if w >= 0 else "no similar place on the other end"] += 1
            if w >= 0: G[a[0], b[0]].append((r, a[2] - int(D[a[0]]["phr_start"]), w))
    log(name, len(C), "contacts that no single chromosome explains", dict(n)); O, S, W, A, Q = [], [], [], [], []
    for (a, b), v in G.items():
        j = J.get(frozenset((arm(a), arm(b))), 0)
        for i, (r, u, w) in enumerate(v):
            o = [abs(u - w2) for r2, _, w2 in v if r2 != r]; O.append([abs(u - w) > t for t in TH]); S.append([np.mean(np.array(o) > t) for t in TH] if o else [np.nan] * 4); W.append(F.get(a, [np.nan] * 4)); A.append(arm(a)); Q.append(j)
    O, S, W, A, Q = map(np.array, (O, S, W, A, Q)); O = O.astype(float)
    def est(k): a = k & ~np.isnan(S[:, 0]); b = k & ~np.isnan(W[:, 0]); return np.array([O[a].mean(0), S[a].mean(0), O[a].mean(0) / S[a].mean(0), O[b].mean(0), W[b].mean(0), O[b].mean(0) / W[b].mean(0)])
    with open(out, "w") as f:
        print("map", "pairs_of_arms", "places", "beyond_kb", "observed_pct", "other_reads_same_ends_pct", "ratio", "low", "high", "explained_contacts_pct", "ratio_explained", "low_explained", "high_explained", sep="\t", file=f)
        for lab, k in (("with shared sequence", Q > 0), ("most similar quarter", Q > q[1]), ("most similar quarter without acrocentric short arms", (Q > q[1]) & np.array([re.match("chr(13|14|15|21|22)_p", a) is None for a in A]))):
            if k.sum() < 30: log(name, lab, k.sum(), "places, too few"); continue
            v = est(k); U = [a for a in sorted(set(A[k])) if (k & (A != a)).sum() > 10]; Z = np.array([est(k & (A != a)) for a in U]); se = np.sqrt((len(U) - 1) / len(U) * np.nansum((Z - np.nanmean(Z, 0)) ** 2, 0))
            for i, t in enumerate(TH): print(name, lab, k.sum(), t // 1000, *(f"{x:.4f}" for x in (100 * v[0, i], 100 * v[1, i], v[2, i], v[2, i] - 2 * se[2, i], v[2, i] + 2 * se[2, i], 100 * v[4, i], v[5, i], v[5, i] - 2 * se[5, i], v[5, i] + 2 * se[5, i])), sep="\t", file=f)
    log("done")
