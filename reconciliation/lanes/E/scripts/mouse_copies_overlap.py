#!/usr/bin/env python3
"""Check overlapping mates, molecule copies and duplicate coordinates among the 'certain'
(3+ extra edits, own edits <= 10) mouse contacts, following scripts/hic/contact_copies.py.

For each map (stage_rep) reads contact_reads/<map>.wg.tsv to select certain/strict contacts,
then reads the PHR monomers of those reads from contact_reads/<map>.tsv.gz. Also recomputes
the cut-site distance and satellite strand (same definitions as contact_direction.py) so the
67 ligation candidates of the paper can be intersected.

usage: mouse_copies_overlap.py OUT.tsv
"""
import bisect, collections, csv, gzip, json, re, sys, time
from multiprocessing import Pool
import numpy as np

UNIT = ("GGAAAATGATAAAAACCACACTGTAGAACATATTAGATGAGTGAGTTACACTGAAAAACACATTCGTTGGAAACGGGATTTGT"
        "AGAACAGTGTATATCAATGAGTTACAATGAGAAACAT")
SITE = "GATC"
X = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33"
C = f"{X}/realdist/contact_reads"
MAPS = [f"{s}_rep{r}" for s in ["leptotene", "zygotene", "pachytene", "diplotene"] for r in (1, 2)]

def rc(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]

def load_sites():
    S = {}; name = None; buf = []
    with gzip.open(f"{X}/mouse_null.ext.fa.gz", "rt") as f:
        for l in f:
            if l.startswith(">"):
                if name: S[name] = "".join(buf).upper()
                name, buf = l[1:].split()[0], []
            else: buf.append(l.strip())
    S[name] = "".join(buf).upper()
    P = collections.defaultdict(list)
    for h, s in S.items():
        c, r = h.rsplit(":", 1); a = int(r.split("-")[0]) - 1
        P[c].append((a, a + len(s), [a + m.start() for m in re.finditer(f"(?={SITE})", s)]))
    return P

def sat_lookup():
    fu = UNIT * 2; bu = rc(UNIT) * 2
    F = {fu[i:i + 11] for i in range(len(fu))}
    B = {bu[i:i + 11] for i in range(len(bu))}
    look = {k: 1 for k in F}; look.update({k: 2 for k in B})
    return look

def sat_strand(seq, strand, look):
    s = seq.upper(); n = len(s) - 10; f = b = 0
    if n <= 0: return "."
    get = look.get
    for i in range(n):
        v = get(s[i:i + 11], 0)
        if v == 1: f += 1
        elif v == 2: b += 1
    v = "+" if f >= .15 * n and f > 5 * b else "-" if b >= .15 * n and b > 5 * f else "."
    if strand == "+" or v == ".": return v
    return "-+"["-+".index(v) - 1]

def site_at(P, c, s, e, st):
    for lo, hi, q in P[c]:
        if lo <= s < hi:
            i = bisect.bisect_left(q, s) if st == "+" else bisect.bisect_right(q, e) - 1
            return 10 ** 6 if not 0 <= i < len(q) else abs(q[i] - (s if st == "+" else e))
    raise SystemExit(f"no end holds {c}:{s}-{e}")

def anchors(x):
    s = x["sequence"]
    if x["strand"] != "+": s = rc(s)
    return ([(i, s[i:i + 20]) for i in (0, 20, 40) if len(s) >= i + 20], 0)

def same(a, b):
    return (not set(a[0]).isdisjoint(b[0])) and abs(a[1] - b[1]) <= 5 + .03 * a[1]

def need(x, y):
    return sum(any(same(a, b) for b in y) for a in x) >= .8 * max(len(x), len(y))

def run_map(m):
    P = load_sites(); look = sat_lookup()
    K = {}
    with open(f"{C}/{m}.wg.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            own = max(int(r["edits_a"]), int(r["edits_b"])); extra = int(r["extra_edits"])
            lvl = ("own edits > 10" if own > 10 and extra >= 3 else
                   "one chromosome explains it" if extra < 3 else "certain")
            if lvl == "certain":
                K[r["read"]] = (extra >= 9, r["end_a"], r["end_b"])
    target = set(K)
    # read only target monomers
    byread = collections.defaultdict(list)
    with gzip.open(f"{C}/{m}.tsv.gz", "rt") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for x in rd:
            if x["read"] in target:
                byread[x["read"]].append(x)
    # per-contact flags
    res = dict(map=m, certain=0, strict=0, overlap=0, overlap_strict=0, near1k_notboth=0,
               near1k_same_dir=0, overlap_near1k=0, overlap_same_dir=0, copies=0, copies_strict=0,
               copies_near1k=0, copies_same_dir=0, dupcoord=0)
    use = collections.OrderedDict(); A = {}; M = {}
    coords = collections.Counter(); info = {}
    for r, rows in byread.items():
        if len(rows) != 2: 
            # Hi-C should have two PHR mates; handle by taking first two
            rows = rows[:2]
        if len(rows) < 2: continue
        strict, ea, eb = K[r]
        a, b = rows
        # overlap: replicate contact_copies.py Hi-C piece check
        s1 = a["sequence"] if a["strand"] == "+" else rc(a["sequence"])
        s2 = b["sequence"] if b["strand"] == "+" else rc(b["sequence"])
        # order of mates in file is not guaranteed /1 then /2; use monomer suffix if present, else order
        x1, x2 = (a, b) if a["monomer"].endswith("/1") else (b, a)
        t1 = x1["sequence"] if x1["strand"] == "+" else rc(x1["sequence"])
        t2 = x2["sequence"] if x2["strand"] == "+" else rc(x2["sequence"])
        b2 = rc(t2)
        ms = {t1[i:i + 30] for i in range(len(t1) - 29)}
        ov = any(b2[i:i + 30] in ms for i in range(len(b2) - 29))
        # direction and cut-site/satellite
        st1, st2 = x1["strand"], x2["strand"]
        aw1 = (st1 == "+") == x1["end"].endswith("p"); aw2 = (st2 == "+") == x2["end"].endswith("p")
        same_dir = aw1 == aw2
        d1 = site_at(P, x1["chrom"], int(x1["start"]), int(x1["stop"]), st1)
        d2 = site_at(P, x2["chrom"], int(x2["start"]), int(x2["stop"]), st2)
        s1c = sat_strand(x1["sequence"], st1, look); s2c = sat_strand(x2["sequence"], st2, look)
        both = "." not in (s1c, s2c)
        near = (d1 + d2) <= 1000 and not both
        res["certain"] += 1; res["strict"] += int(strict)
        res["overlap"] += int(ov); res["overlap_strict"] += int(ov and strict)
        res["near1k_notboth"] += int(near); res["near1k_same_dir"] += int(near and same_dir)
        res["overlap_near1k"] += int(ov and near); res["overlap_same_dir"] += int(ov and near and same_dir)
        key = tuple(sorted(((x1["end"], int(x1["start"]), int(x1["stop"])),
                            (x2["end"], int(x2["start"]), int(x2["stop"])))))
        coords[key] += 1
        info[r] = (strict, ov, near, same_dir, key)
        use[r] = [(0, 1)]
        A[r] = [anchors(x1), anchors(x2)]
        M[r] = A[r]
    # copies: replicate copies() restricted to target reads
    out = set(); Kl = collections.defaultdict(list)
    for r in use:
        if len(A[r]) < 2: continue
        k = {(x, y) if x <= y else (y, x) for x in A[r][0][0] for y in A[r][1][0]}
        if any(need(A[r], A[q]) and need(A[q], A[r]) for q in {q for z in k for q in Kl[z]}):
            out.add(r)
        else:
            for z in k: Kl[z].append(r)
    for r in out:
        strict, ov, near, same_dir, key = info[r]
        res["copies"] += 1; res["copies_strict"] += int(strict)
        res["copies_near1k"] += int(near); res["copies_same_dir"] += int(near and same_dir)
    res["dupcoord"] = sum(v - 1 for v in coords.values() if v > 1)
    res["dupcoord_near1k"] = sum(coords[info[r][4]] - 1 for r in info if info[r][2])
    return res

def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "tables/copies_overlap.tsv"
    with Pool(8) as p:
        rows = p.map(run_map, MAPS)
    cols = list(rows[0].keys())
    with open(out, "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r[c]) for c in cols) + "\n")
    tot = collections.Counter()
    for r in rows: tot.update({k: v for k, v in r.items() if k != "map"})
    print(dict(tot))

if __name__ == "__main__":
    main()
