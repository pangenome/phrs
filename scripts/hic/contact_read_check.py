#!/usr/bin/env python3
"""Read-by-read check of the contacts between PHRs of different chromosomes (reads of contact_reads.py). A contact (monomer x in the PHR of end A, monomer y in the PHR of end B) that a misplaced monomer creates has one end where
both monomers fit as well as in their own places. For every contact: edit distance of x and y to the 500 kb of every end (edlib, both strands), and the end C with the smallest extra edits = [d(x, C) - d(x, A)] + [d(y, C) - d(y, B)],
where a negative difference counts 0. Contacts with many extra edits cannot come from one end. usage: contact_read_check.py READS_TSV_GZ[,..] DOMAINS_TSV EXT_FASTA_GZ OUT_TSV [MIN_MAPQ [N_CONTACTS]]
With RECHECK=OUT_TSV of an earlier run on the same reads (environment) only its certain contacts (3 or more extra edits, own edits at most 10) are checked again, without homopolymer lengths (every run of a base becomes one base),
because nanopore reads have systematic errors in them."""
import csv, functools, gzip, os, re, sys, collections, time, numpy as np, edlib
from multiprocessing import Pool
rd, dom, fa, out = sys.argv[1:5]; mq = int(sys.argv[5]) if len(sys.argv) > 5 else 0; lim = int(sys.argv[6]) if len(sys.argv) > 6 else 0
D = list(csv.DictReader(open(dom), delimiter="\t")); comp = str.maketrans("ACGTN", "TGCAN"); seq, k = {}, None
for l in gzip.open(fa, "rt"):
    if l[0] == ">": k = l[1:].split()[0]; seq[k] = []
    else: seq[k].append(l.strip().upper())
E = {d["end"]: "".join(seq[f"{d['chrom']}:{int(d['ext_start']) + 1}-{d['ext_end']}"]) for d in D}; R = collections.defaultdict(list)
for f, p in enumerate(rd.split(",")):
    for x in csv.DictReader(gzip.open(p, "rt"), delimiter="\t"):
        if x["region"] == "PHR" and int(x["mapq"]) >= mq: R[f, x["read"]].append(x)
P = [(x, y) for v in R.values() for i, x in enumerate(v) for y in v[i + 1:] if x["chrom"] != y["chrom"]]; print(time.strftime("%H:%M:%S"), f"{len(R)} reads, {len(P)} contacts at MAPQ {mq} or more", file=sys.stderr, flush=True)
if lim and lim < len(P): P = [P[i] for i in np.random.default_rng(1).choice(len(P), lim, replace=False)]
if os.environ.get("RECHECK"):
    K = list(csv.DictReader(open(os.environ["RECHECK"]), delimiter="\t")); assert len(K) == len(P) and all(x["end"] == k["end_a"] and y["end"] == k["end_b"] for (x, y), k in zip(P, K)); one_base = lambda s: re.sub(r"(.)\1+", r"\1", s); E = {e: one_base(s) for e, s in E.items()}
    P = [tuple(dict(m, sequence=one_base(m["sequence"])) for m in c) for c, k in zip(P, K) if int(k["extra_edits"]) >= 3 and max(int(k["edits_a"]), int(k["edits_b"])) <= 10]; print(time.strftime("%H:%M:%S"), f"{len(P)} certain contacts checked again without homopolymer lengths", file=sys.stderr, flush=True)
@functools.lru_cache(200000)
def dist(q, e, k): return min((r if r >= 0 else k + 1) for r in (edlib.align(z, E[e], mode="HW", task="distance", k=k)["editDistance"] for z in (q, q.translate(comp)[::-1])))
def one(c):
    x, y = c; own = [dist(m["sequence"], m["end"], 60) for m in c]; best = None  # places with more than 40 extra edits count as 41
    for e in [x["end"], y["end"]] + [e for e in E if e not in (x["end"], y["end"])]:
        d = [0 if m["end"] == e else max(dist(m["sequence"], e, o + 40) - o, 0) for m, o in zip(c, own)]
        if best is None or sum(d) < best[0]: best = (sum(d), e, *d)
        if best[0] == 0: break
    return [x["read"], x["end"], y["end"], x["mapq"], y["mapq"], len(x["sequence"]), len(y["sequence"]), *own, *best]
with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 16))) as p, open(out, "w") as o:
    print("read", "end_a", "end_b", "mapq_a", "mapq_b", "length_a", "length_b", "edits_a", "edits_b", "extra_edits", "one_end", "extra_a", "extra_b", sep="\t", file=o)
    for i, r in enumerate(p.imap(one, P, chunksize=64)): print(*r, sep="\t", file=o)
print(time.strftime("%H:%M:%S"), "done", len(P), file=sys.stderr)
