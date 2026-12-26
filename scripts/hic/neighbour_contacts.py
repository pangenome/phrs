#!/usr/bin/env python3
"""Hi-C contacts between the sequences next to the PHRs of two chromosomes, only with reads that have one place: each mate needs at least 3 extra edits on every other chromosome of its genome (the maternal and the paternal copy of a
chromosome, and its unplaced contigs, count as one). No model of misplaced reads is needed. Pairs whose mates overlap do not count, nor the copies of a molecule among the contacts with 3 or more extra edits (contact_copies.py).
  neighbour_contacts.py windows CALLS_TSV SAMPLE CONTIG_RENAME_TSV FAI KB OUT_TSV    windows of KB kb from the inner edge of every PHR of a genome, in the columns of the domain tables (phr_start, phr_end = the window). Then
                                                                                     hic_contact_reads.sbatch real with DOMAINS=OUT_TSV and OTHER_CHROMOSOMES=1
  neighbour_contacts.py ends WINDOWS_TSV < GENOME_FA > OUT_FA                        the chromosome ends with a window, from the telomere to the far border of the window and 1 kb
  neighbour_contacts.py reads READS_TSV_GZ OUT_TSV [ENDS_EDITS_TSV_GZ]               the different mates with at most 10 edits, for genome_edits (places with up to 8 more edits). With the places on the chromosome ends: only the mates of the
                                                                                     contacts whose two mates have no place on another chromosome there as good as their own, the others cannot have one place in the genome
  neighbour_contacts.py table READS_TSV_GZ EDITS_TSV_GZ[,..] DOMAINS_TSV OUT_TSV     one line per contact: ends, distances from the PHR, direction, extra edits of each mate on the best other chromosome (9 = none with at most 8).
                                                                                     When the smaller of the two is 0 the other one is not exact (looked for only on the chromosome ends)
  neighbour_contacts.py pairs WINDOWS_TSV OUT_TSV < ALLVALIDPAIRS                    the same columns from the pairs of HiC-Pro without a look at the reads: the lower mapping quality of the two mates, at most 9, stands in for the extra edits
  neighbour_contacts.py arms MAPS_TSV OUTDIR LOW HIGH                                tables of contact_certain_ratio.py from the contacts whose two mates lie between LOW and HIGH bases from their PHR. MAPS_TSV: name, contacts (output of table),
                                                                                     windows, arms (similarity of the pairs of arms), covariates, cytobands, groups. The effects of the arms hold the coverage of the windows"""
import collections, csv, gzip, os, re, sys
from contact_copies import copies
rd = lambda p: csv.DictReader(gzip.open(p, "rt") if p.endswith(".gz") else open(p), delimiter="\t"); base = lambda c: (re.match(r"chr[0-9XYM]+", c) or ["unplaced"])[0]
def contacts(p):  # pairs of mates on different chromosomes, without the pairs whose mates overlap
    R = collections.defaultdict(list)
    for x in rd(p): R[x["read"]].append(x)
    assert all(len(v) == 2 for v in R.values()); one = {r for r, v in R.items() if base(v[0]["chrom"]) == base(v[1]["chrom"])}; piece = copies([p], {})[1]; print(len(R), "pairs,", len(one), "left out with both mates on one chromosome,", len(piece), "with mates that overlap", file=sys.stderr); return [v for r, v in R.items() if r not in one and (0, r) not in piece]
key = lambda x: (x["sequence"], int(x["edits"]))
def ids(C):
    d = {}
    for v in C:
        if few(v): [d.setdefault(key(x), len(d)) for x in v]
    return d
def places(files, d):  # extra edits of every mate on every chromosome where it has a place
    own = {i: e for (s, e), i in d.items()}; O = collections.defaultdict(dict)
    for p in files:
        for l in gzip.open(p, "rt"): i, c, k, _ = l.split("\t"); i, c = int(i), base(c); O[i][c] = min(O[i].get(c, 99), max(int(k) - own[i], 0))
    assert len(O) == len(own) and all(min(v.values()) == 0 for v in O.values()), "a mate without its own place"; return O
few = lambda v: max(int(x["edits"]) for x in v) <= 10
other = lambda v, d, O: [min((k for c, k in O[d[key(x)]].items() if c != base(x["chrom"])), default=9) for x in v]
cmd, *a = sys.argv[1:]
if cmd == "windows":
    calls, sample, ren, fai, kb, out = a; N = dict(l.rstrip("\n").split("\t")[:2] for l in open(ren)); size = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}; n = collections.Counter(); W = int(kb) * 1000
    with open(out, "w") as o:
        print("end", "chrom", "arm", "phr_start", "phr_end", "flank_start", "flank_end", "ext_start", "ext_end", "edge", sep="\t", file=o)
        for r in rd(calls):
            if not r["seq"].startswith(sample + "#"): continue
            if r["region_start"] == ".": n["flanks without a PHR"] += 1; continue
            c, x = r["seq"].rsplit(":", 1); s = int(x.split("-")[0]); c = N[c]; q = r["arm"] == "qarm"; assert base(c) == r["self_chr"]; e = s + int(r["region_start" if q else "region_end"]); u, v = (max(e - W, 0), e) if q else (e, min(e + W, size[c]))
            n["windows"] += 1; n["shorter windows (end of the contig)"] += v - u < W; print(f"{c}_{'q' if q else 'p'}", c, "q" if q else "p", u, v, u, v, u, v, e, sep="\t", file=o)
    print(sample, dict(n), file=sys.stderr); assert n["windows"]
elif cmd == "ends":
    W = collections.defaultdict(list); n = 0
    for x in rd(a[0]): W[x["chrom"]].append((0, int(x["phr_end"]) + 1000) if x["end"].endswith("_p") else (int(x["phr_start"]) - 1000, None))
    def cut(c, s):
        for u, v in W.pop(c, []): t = "".join(s)[max(u, 0):v]; print(f">{c}:{u}\n{t}"); global n; n += len(t)
    c, s = None, []
    for l in sys.stdin:
        if l[0] == ">": cut(c, s); c, s = l[1:].split()[0], []
        elif c in W: s.append(l.strip())
    cut(c, s); assert not W, W; print(n, "bases of chromosome ends", file=sys.stderr)
elif cmd == "reads":
    C = contacts(a[0]); d = ids(C); print(len(C), "contacts between windows of different chromosomes,", len(d), "different mates with at most 10 edits", file=sys.stderr); use = set(d.values())
    if len(a) > 2: O = places(a[2:], d); L = [v for v in C if few(v) and min(other(v, d, O)) >= 1]; use = {d[key(x)] for v in L for x in v}; print(len(L), "contacts without a place as good on another chromosome end,", len(use), "different mates", file=sys.stderr)
    with open(a[1], "w") as o: o.writelines(f"{i}\t{s}\t{e + 8}\n" for (s, e), i in d.items() if i in use)
elif cmd == "pairs":
    import bisect
    B = collections.defaultdict(list); n = collections.Counter()
    for x in rd(a[0]): B[x["chrom"]].append((int(x["phr_start"]), int(x["phr_end"]), x["end"], int(x["edge"])))
    for v in B.values(): v.sort(); assert all(x[1] <= y[0] for x, y in zip(v, v[1:])), "windows overlap"
    K = {c: [x[0] for x in v] for c, v in B.items()}
    def find(c, p): i = bisect.bisect_right(K[c], p) - 1; return B[c][i] if i >= 0 and p < B[c][i][1] else None
    with open(a[1], "w") as o:
        print("read", "end_a", "end_b", "distance_a", "distance_b", "same_direction", "mapq", "edits_a", "edits_b", "other_a", "other_b", sep="\t", file=o)
        for l in sys.stdin:
            f = l.split("\t"); n["pairs"] += 1
            if f[1] == f[4] or f[1] not in K or f[4] not in K or base(f[1]) == base(f[4]): continue
            x = find(f[1], int(f[2])); y = x and find(f[4], int(f[5]))
            if y: q = min(int(f[10]), int(f[11])); n["between windows"] += 1; print(f[0], x[2], y[2], abs(int(f[2]) - x[3]), abs(int(f[5]) - y[3]), int(((f[3] == "+") == x[2].endswith("_p")) == ((f[6].strip() == "+") == y[2].endswith("_p"))), q, 0, 0, min(q, 9), min(q, 9), sep="\t", file=o)
    print(a[0], dict(n), file=sys.stderr)
elif cmd == "arms":
    import numpy as np
    arm = lambda e: base(e) + e[-2:]; low, high = int(a[2]), int(a[3]); os.makedirs(a[1], exist_ok=True); names = []
    for r in rd(a[0]):
        W = list(rd(r["windows"])); A = sorted({arm(x["end"]) for x in W}); ix = {x: i for i, x in enumerate(A)}; g = r["groups"].split(";"); n = collections.Counter(); R = []; code = lambda x, y: min(ix[x], ix[y]) * len(A) + max(ix[x], ix[y]); names.append(r["name"])
        with open(f"{a[1]}/{r['name']}.domains.tsv", "w") as o:
            print("end", "chrom", "phr_start", "phr_end", sep="\t", file=o)
            for x in W: c = base(x["chrom"]) + ("_MATERNAL" if "MATERNAL" in x["chrom"] else "_PATERNAL" if "PATERNAL" in x["chrom"] else ""); print(c + x["end"][-2:], c, x["phr_start"], x["phr_end"], sep="\t", file=o)
        for i, x in enumerate(rd(r["contacts"])):
            n["contacts"] += 1; k = min(int(x["other_a"]), int(x["other_b"]))
            if not all(low <= int(x[q]) < high for q in ("distance_a", "distance_b")): n["outside the distances"] += 1; continue
            n["with one place, 3 or more extra edits"] += k >= 3; n["with one place, 9 or more"] += k >= 9; R.append((code(arm(x["end_a"]), arm(x["end_b"])), 0, k, i, 1, 1, 9))
        T = [(q, 0, 99, q, 0, 1, 9, 1) for q in sorted({code(arm(x["end"]), arm(y["end"])) for x in W for y in W if base(x["chrom"]) != base(y["chrom"])})]
        np.savez_compressed(f"{a[1]}/{r['name']}.npz", arms=np.array(A), real=np.array(R, float), true=np.array(T, float), files=np.array([f"{a[1]}/{r['name']}.domains.tsv", r["arms"], r["covariates"], r["cytobands"]]), total=np.array([len(R), len(R)]), groups=np.array([z.split("=")[0] for z in g]),
            kind=np.array([next((i for i, z in enumerate(g, 1) if re.search(z.split("=")[1], x)), 0) for x in A])); print(r["name"], len(W), "windows,", len(A), "arms,", len(T), "pairs of arms,", dict(n))
    open(f"{a[1]}/maps.txt", "w").write("\n".join(names) + "\n")
else:
    C = contacts(a[0]); d = ids(C); O = places(a[1].split(","), d); n = collections.Counter(); D = {x["end"]: int(x["edge"]) for x in rd(a[2])}; copy = copies([a[0]], {(0, v[0]["read"]): [(0, 1)] for v in C if few(v) and min(other(v, d, O)) >= 3})[0]
    with open(a[3], "w") as o:
        print("read", "end_a", "end_b", "distance_a", "distance_b", "same_direction", "mapq", "edits_a", "edits_b", "other_a", "other_b", sep="\t", file=o)
        for v in C:
            n["contacts"] += 1
            if not few(v): n["more than 10 edits"] += 1; continue
            if (0, v[0]["read"]) in copy: n["copies of a molecule"] += 1; continue
            z = other(v, d, O); y = [abs((int(x["start"]) + int(x["stop"])) // 2 - D[x["end"]]) for x in v]; w = [(x["strand"] == "+") == x["end"].endswith("_p") for x in v]
            n["both mates with one place (3 or more extra edits)"] += min(z) >= 3; n["both mates with one place (9 or more)"] += min(z) >= 9; print(v[0]["read"], v[0]["end"], v[1]["end"], *y, int(w[0] == w[1]), min(int(x["mapq"]) for x in v), v[0]["edits"], v[1]["edits"], *z, sep="\t", file=o)
    print(a[0], dict(n), file=sys.stderr)
