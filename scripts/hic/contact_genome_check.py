#!/usr/bin/env python3
"""Certain contacts of contact_read_check.py against the whole genome, not only the chromosome ends: a misplaced pair can also come from a copy inside a chromosome. For every contact with 3 or more extra edits (own edits at most 10)
genome_edits.cpp gives the smallest edits of each of its two monomers on every sequence of the genome, up to 8 more than its own. The extra edits become the smallest over the ends and over all sequences, where both monomers can be
anywhere on the same sequence (at any distance, so true contacts are lost too, and the recognized share needs the same check).
usage: contact_genome_check.py reads READS_TSV_GZ[,..] CHECK_TSV OUT_READS_TSV        then genome_edits, then
       contact_genome_check.py join  READS_TSV_GZ[,..] CHECK_TSV GENOME_EDITS_TSV OUT_CHECK_TSV   (same columns, one_end = the sequence when it explains the contact better than an end, and other_a, other_b:
       the extra edits of each monomer on the best other place, another chromosome of the genome or another chromosome end of ENDS_FA, 9 = none with at most 8, NA = contact not searched. genome_edits runs on the genome and on the ends, named chrom:start-end)
SUBSET=N (environment, both modes): only N contacts of CHECK_TSV drawn at random (fixed seed), for large sets of simulated true contacts
CERTAIN_OF=TSV (environment, both modes): CHECK_TSV is the check without homopolymer lengths of the certain contacts of TSV (RECHECK in contact_read_check.py), the genome must come without homopolymer lengths too
The maternal and the paternal copy of a chromosome count as one sequence (HOMOLOGS=0 in the environment keeps them apart): a contact between the two copies of a chromosome with one monomer placed on a similar arm is not certain.
X and Y count as two chromosomes (contact_certain_ratio.py leaves out the pairs Xp-Yp and Xq-Yq). Own edits = the smallest edits of a monomer in its own 500 kb end, which can be fewer than at the place of the alignment"""
import collections, csv, gzip, os, random, re, sys
mode, rd, ck = sys.argv[1:4]; R = collections.defaultdict(list)
for f, p in enumerate(rd.split(",")):
    for x in csv.DictReader(gzip.open(p, "rt"), delimiter="\t"):
        if x["region"] == "PHR": R[f, x["read"]].append((x["end"], x["chrom"], x["sequence"]))
P = [(x, y) for v in R.values() for i, x in enumerate(v) for y in v[i + 1:] if x[1] != y[1]]; K = list(csv.DictReader(gzip.open(ck, "rt") if ck.endswith(".gz") else open(ck), delimiter="\t"))
if os.environ.get("CERTAIN_OF"):
    H = list(csv.DictReader(open(os.environ["CERTAIN_OF"]), delimiter="\t")); assert len(H) == len(P) and all(x[0] == k["end_a"] and y[0] == k["end_b"] for (x, y), k in zip(P, H)), (len(H), len(P))
    P = [tuple((*m[:2], re.sub(r"(.)\1+", r"\1", m[2])) for m in c) for c, k in zip(P, H) if int(k["extra_edits"]) >= 3 and max(int(k["edits_a"]), int(k["edits_b"])) <= 10]
N = int(os.environ.get("SUBSET", 0)); draw = lambda x: [x[i] for i in sorted(random.Random(1).sample(range(len(x)), N))]
if N and len(K) == N < len(P): P = draw(P); N = 0  # CHECK_TSV holds the subset already
assert len(P) == len(K) and all(x[0] == k["end_a"] and y[0] == k["end_b"] for (x, y), k in zip(P, K)), (len(P), len(K))
if N: K, P = draw(K), draw(P)
C = [(k, x[2], y[2], int(k["edits_a"]), int(k["edits_b"])) for (x, y), k in zip(P, K) if int(k["extra_edits"]) >= 3 and max(int(k["edits_a"]), int(k["edits_b"])) <= 10]; ids = {}; top = lambda e: e + 8
for k, x, y, a, b in C: ids.setdefault((x, a), len(ids)); ids.setdefault((y, b), len(ids))
print(len(K), "contacts,", len(C), "with 3 or more extra edits,", len(ids), "different monomers", file=sys.stderr)
if mode == "reads":
    with open(sys.argv[4], "w") as o: o.writelines(f"{i}\t{s}\t{top(e)}\n" for (s, e), i in ids.items())
else:
    D = collections.defaultdict(dict); n = collections.Counter(); own = {i: e for (s, e), i in ids.items()}
    seqname = (lambda c: re.sub(r"(_MATERNAL|_PATERNAL)?(:\d+-\d+)?$", "", c)) if os.environ.get("HOMOLOGS", "1") != "0" else (lambda c: c)
    arm = lambda c: re.sub(r"_(MATERNAL|PATERNAL)", "", c.split(":")[0]) + ("" if ":" not in c else "_p" if int(c.split(":")[1].split("-")[0]) < 5e6 else "_q"); O = collections.defaultdict(dict)
    for l in open(sys.argv[4]):
        i, c, d, _ = l.split("\t"); i, a, c = int(i), arm(c), seqname(c); x = max(int(d) - own[i], 0); D[i][c] = min(D[i].get(c, 99), x); O[i][a] = min(O[i].get(a, 99), x)
    other = lambda i, e: min((x for a, x in O[i].items() if a not in (arm(e), arm(e)[:-2])), default=9)  # e: name of an end, chr10_MATERNAL_q
    assert all(D[i] and min(D[i].values()) == 0 for i in own), "a monomer without its own place"
    for k, x, y, a, b in C:
        u, v = D[ids[x, a]], D[ids[y, b]]; p, q = top(a) + 1 - a, top(b) + 1 - b; best = min(((u.get(c, p) + v.get(c, q), c, u.get(c, p), v.get(c, q)) for c in set(u) | set(v))); n["contacts"] += 1; o = int(k["extra_edits"])
        if best[0] < o: n["fewer extra edits on a sequence of the genome"] += 1; n["fewer than 3 now"] += best[0] < 3; n["fewer than 9 now, 9 or more before"] += best[0] < 9 <= o; k["extra_edits"], k["one_end"], k["extra_a"], k["extra_b"] = best
        if best[0] < 3: n["explained by " + best[1]] += 1
        k["other_a"], k["other_b"] = other(ids[x, a], k["end_a"]), other(ids[y, b], k["end_b"]); n["a monomer as good on another arm or chromosome"] += min(k["other_a"], k["other_b"]) == 0
    with open(sys.argv[5], "w") as o: w = csv.DictWriter(o, [*(c for c in K[0] if c not in ("other_a", "other_b")), "other_a", "other_b"], restval="NA", delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(K)
    print(*(f"{a}: {b}" for a, b in n.most_common()), sep="\n", file=sys.stderr)
