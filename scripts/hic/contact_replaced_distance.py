#!/usr/bin/env python3
"""Distance between the two pieces of every contact between PHRs of two arms on the chromosome end that explains it (contact_genome_check.py, column one_end, at most 2 extra edits). Two pieces of one chromosome lie mostly close together,
the two pieces of a true contact lie at independent places. A piece placed on that end keeps its place, the other one is aligned there with edlib, and we take the smallest distance between their equally good places.
As a comparison the second piece comes from up to 5 other reads with the same three ends (column shuffled). MAXEDITS (environment, default 60): most edits of a piece in its own end.
usage: contact_replaced_distance.py NAME READS_TSV_GZ[,..] CHECK_TSV DOMAINS_TSV EXT_FASTA_GZ OUT_NPZ     then contact_true_ceiling.py"""
import csv, gzip, re, sys, collections, os, time, numpy as np, edlib
from multiprocessing import Pool
name, reads, check, dom, fa, out = sys.argv[1:7]; log = lambda *m: print(time.strftime("[%H:%M:%S]"), *m, flush=True); arm = lambda e: re.sub("_MATERNAL|_PATERNAL", "", e); comp = str.maketrans("ACGTN", "TGCAN")
D = {d["end"]: d for d in csv.DictReader(open(dom), delimiter="\t")}; seq, k = {}, None
for l in gzip.open(fa, "rt"):
    if l[0] == ">": k = l[1:].split()[0]; seq[k] = []
    else: seq[k].append(l.strip().upper())
E = {e: "".join(seq[f"{d['chrom']}:{int(d['ext_start']) + 1}-{d['ext_end']}"]) for e, d in D.items()}
R = collections.defaultdict(list)
for f, p in enumerate(reads.split(",")):
    for x in csv.DictReader(gzip.open(p, "rt"), delimiter="\t"):
        if x["region"] == "PHR": R[f, x["read"]].append((x["end"], x["chrom"], (int(x["start"]) + int(x["stop"])) // 2, x["sequence"]))
P = [(r, x, y) for r, v in R.items() for i, x in enumerate(v) for y in v[i + 1:] if x[1] != y[1]]; K = csv.DictReader(open(check), delimiter="\t"); n = collections.Counter(); C = []
for (r, x, y), c in zip(P, K, strict=True):
    assert x[0] == c["end_a"] and y[0] == c["end_b"], (r, c)
    if arm(x[0]) == arm(y[0]): n["the two copies of one arm (left out)"] += 1; continue
    n["contacts between two arms"] += 1; ea, eb, ex = int(c["edits_a"]), int(c["edits_b"]), int(c["extra_edits"])
    if max(ea, eb) > int(os.environ.get("MAXEDITS", 60)): n["too many own edits (left out)"] += 1; continue
    n["more than 10 own edits"] += max(ea, eb) > 10
    if ex > 2: n["no single chromosome explains it"] += 1; continue
    if c["one_end"] not in E: n["explained by the inside of a chromosome only (left out)"] += 1; continue
    n["explained by one chromosome end"] += 1; n["of these by a third end"] += c["one_end"] not in (x[0], y[0]); C.append((r, x[0], y[0], c["one_end"], (x[3], ea), (y[3], eb), None if c["one_end"] != x[0] else x[2] - int(D[x[0]]["ext_start"]), None if c["one_end"] != y[0] else y[2] - int(D[y[0]]["ext_start"])))
log(name, dict(n)); T = sorted({(q, e, c[3]) for c in C for (q, e), own in ((c[4], c[6]), (c[5], c[7])) if own is None})
def places(t):
    q, e, end = t; b = None
    for z in (q, q.translate(comp)[::-1]):
        r = edlib.align(z, E[end], mode="HW", task="locations", k=e + 2)
        if r["editDistance"] >= 0 and (b is None or r["editDistance"] <= b[0]): v = [(s + f) // 2 for s, f in r["locations"] if s is not None]; b = (r["editDistance"], v + (b[1] if b and b[0] == r["editDistance"] else []))
    return np.unique(b[1]) if b else np.zeros(0, int)
if __name__ == "__main__":
    log(f"{len(T)} alignments of a piece to an end")
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 2))) as p: L = dict(zip(T, p.imap(places, T, chunksize=200)))
    log("aligned, pieces without a place", sum(len(v) == 0 for v in L.values())); g = lambda c, i: np.array([c[6 + i]]) if c[6 + i] is not None else L[(*c[4 + i], c[3])]; near = lambda a, b: np.abs(a[:, None] - b[None]).min() if len(a) and len(b) else -1
    X = [(c, g(c, 0), g(c, 1)) for c in C]; X = [(c, a, b) for c, a, b in X if len(a) and len(b)]; G = collections.defaultdict(list); rng = np.random.default_rng(1)
    for i, (c, a, b) in enumerate(X): G[c[1:4]].append(i)
    per = collections.Counter(c[0] for c, _, _ in X); obs = []; w = []; ends = []; raw = []; idx = []; one = 0
    for v in G.values():
        v = [v[i] for i in rng.permutation(len(v))]; rd = [X[i][0][0] for i in v]
        if len(set(rd)) < 2: one += len(v); continue
        for m, i in enumerate(v):  # pieces of up to 5 other reads of the group
            o = [v[(m + s) % len(v)] for s in range(1, len(v)) if rd[(m + s) % len(v)] != rd[m]][:5] if len(v) < 200 else [v[(m + s) % len(v)] for s in range(1, 60) if rd[(m + s) % len(v)] != rd[m]][:5]
            if not o: continue
            d = [near(X[i][1], X[j][2]) for j in o]; raw.append((d + [-1] * 5)[:5]); idx.append(i); obs.append(near(X[i][1], X[i][2])); w.append(1 / per[rd[m]]); ends.append(X[i][0][3])
    obs, w, ends = map(np.array, (obs, w, ends)); log(f"used {len(obs)} contacts, alone in their group (left out) {one}, weight {w.sum():.0f} reads")
    np.savez_compressed(out, distance=obs, shuffled=np.array(raw), weight=w, end=ends, ends_placed=np.array([X[i][0][1:3] for i in idx]), places=np.array([(len(X[i][1]), len(X[i][2])) for i in idx])); log('saved')
