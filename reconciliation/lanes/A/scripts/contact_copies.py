#!/usr/bin/env python3
"""Reads of a contact table (contact_reads.py, hic_contact_reads.py) that do not count as a contact of their own.
Copies of one molecule: HiC-Pro drops copies by position, but the copies of a mate that fits several ends equally well are placed at different ends and stay. A read is a copy of an earlier one when both hold the same contact
(both of its pieces are the same) and at least 80% of the monomers of both are the same. Two mates of Hi-C are the same with the same 20 bases at the same distance (0, 20 or 40) from the start of their alignment, two monomers of Pore-C or CiFi with the same length
(5 bases and 3%) and one of the three 21-mers with the lowest checksum (both strands), so the strand and a few sequencing errors do not matter (96% of made-up copies with 1% errors are found, a third to a half of those with 5%).
Only for contacts that no single chromosome explains: an uncut piece gives the same monomers in all the molecules of a place. The first read stays with its places, so the order of the reads decides on which of several equal ends the molecule counts.
One piece of DNA read from both sides: Hi-C pairs whose two mates share 30 bases in opposite directions.
copies(PATHS, USE): USE = {(file number, read): [(i, j), ..]}, the contacts (numbers of the two monomers among those of the read in PHRs). Gives the reads of USE that are copies and all the pairs whose mates overlap"""
import collections, csv, gzip, heapq, sys, zlib
T = str.maketrans("ACGTN", "TGCAN"); rc = lambda s: s.translate(T)[::-1]
def anchors(x):
    s = x["sequence"]
    if x["monomer"][-2:] in ("/1", "/2"): s = s if x["strand"] == "+" else rc(s); return [(i, s[i:i + 20]) for i in (0, 20, 40) if len(s) >= i + 20], 0
    return heapq.nsmallest(3, {zlib.crc32(t[i:i + 21].encode()) for t in (s, rc(s)) for i in range(len(t) - 20)}), int(x["length"])
same = lambda a, b: not set(a[0]).isdisjoint(b[0]) and abs(a[1] - b[1]) <= 5 + .03 * a[1]
def copies(paths, use):
    M, A = collections.defaultdict(list), collections.defaultdict(list); out, piece, mate = set(), set(), {}; n = 0; K = collections.defaultdict(list)
    for f, p in enumerate(paths):
        for x in csv.DictReader(gzip.open(p, "rt"), delimiter="\t"):
            r = (f, x["read"])
            if r in use: A[r].append(anchors(x)); M[r] += A[r][-1:] * (x["region"] == "PHR")
            if x["monomer"][-2:] not in ("/1", "/2"): continue
            s = x["sequence"] if x["strand"] == "+" else rc(x["sequence"])
            if r not in mate: mate[r] = s; continue
            n += 1; a, b = mate.pop(r), rc(s); m = {a[i:i + 30] for i in range(len(a) - 29)}
            if any(b[i:i + 30] in m for i in range(len(b) - 29)): piece.add(r)
    for r in use:
        k = {(x, y) if x <= y else (y, x) for i, j in use[r] for x in M[r][i][0] for y in M[r][j][0]}; found = lambda u, v: sum(any(same(x, y) for y in v) for x in u) >= .8 * max(len(u), len(v))
        if any(found(A[r], A[q]) and found(A[q], A[r]) for q in {q for z in k for q in K[z]}): out.add(r)
        else: [K[z].append(r) for z in k]
    print("; ".join([f"copies of a molecule: {len(out)} of {len(use)} reads with a contact that no single chromosome explains ({100 * len(out) / max(len(use), 1):.2f}%)"] * bool(use) + [f"pairs whose mates overlap: {len(piece)} of {n} ({100 * len(piece) / max(n, 1):.2f}%)"] * bool(n)), file=sys.stderr); return out, piece
