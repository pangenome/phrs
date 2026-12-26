#!/usr/bin/env python3
"""Are contacts between PHRs of two chromosomes ligations, or the two sides of one uncut piece of DNA whose reads fall on two similar ends? A test on the real reads, without simulation.
A ligation joins two pieces in any direction, so the two reads have the same direction (from the telomere of their end, or on the strand of a satellite unit) in half of the contacts. The two mates of one uncut piece run towards each other (always
opposite), the monomers of an uncut piece of a Pore-C or CiFi read keep one direction (always the same).
  contact_direction.py classes NAME DOMAINS_TSV ARMS_TSV CHECK READS_LIST LEFT_OUT_REGEX     share of contacts with the same direction by class of PHR similarity (lower, third, most similar quarter of the pairs of arms with shared sequence, as
      in contact_certain_ratio.py), for contacts that one chromosome explains and for the certain ones (3 and 9 extra edits, own edits at most 10), all arms and without the arms of the regex,
      and by group of ends: two arms of the regex, Xp-Yp and Xq-Yq, pairs with one arm of the regex or one X or Y arm, all the other pairs. One vote per read for the mean and its standard error, certain contacts without the copies of a molecule, pairs whose mates overlap are never certain (contact_copies.py)
  contact_direction.py satellite NAME DOMAINS_TSV ENDS_FA_GZ CUT_SITE UNIT CHECK[,..] READS_TSV_GZ[,..]     Hi-C: strand of the two mates on a satellite unit (11-mers of the unit on one strand in at least 15% of the mate and 5 times those of the
      other strand), and sum of the distances from the 5' end of each mate, in reading direction, to the next cut site: the length that a ligated fragment would have (at most 1 kb = can be a ligation)"""
import bisect, collections, csv, gzip, re, sys, time, numpy as np
from contact_copies import copies
rd = lambda p: csv.DictReader(gzip.open(p, "rt") if p.endswith(".gz") else open(p), delimiter="\t"); arm = lambda e: re.sub("_MATERNAL|_PATERNAL", "", e); away = lambda x: (x["strand"] == "+") == x["end"].endswith("p"); log = lambda *a: print(time.strftime("[%H:%M:%S]"), *a, file=sys.stderr, flush=True)
level = lambda k: "own edits > 10" if max(int(k["edits_a"]), int(k["edits_b"])) > 10 and int(k["extra_edits"]) >= 3 else "one chromosome explains it" if int(k["extra_edits"]) < 3 else "certain"
def classes(name, dom, ar, chk, reads, out):
    J = {frozenset((r["arm_a"], r["arm_b"])): float(r["mean_jaccard"]) for r in rd(ar) if r["arm_a"] != r["arm_b"]}; E = [(arm(d["end"]), arm(d["chrom"])) for d in rd(dom)]; P = {frozenset((a, b)) for i, (a, c) in enumerate(E) for b, d in E[i + 1:] if a != b and c != d and frozenset((a, b)) in J}
    cut = np.quantile([J[p] for p in P if J[p] > 0], [.5, .75]); cl = {p: ("lower", "third quarter", "most similar quarter")[int(np.digitize(J[p], cut, right=True))] for p in P}; XY = {"X", "Y"}
    def group(p): a, b = sorted(p); l = [bool(re.search(out, x)) for x in (a, b)]; return "group: two arms left out" if all(l) else "group: Xp-Yp and Xq-Yq" if {a[3], b[3]} == XY and a[-1] == b[-1] else ("group: one arm left out or one X or Y arm, " if any(l) or XY & {a[3], b[3]} else "group: other arms, ") + cl[p]
    gr = {p: group(p) for p in P}; R = []; C = collections.defaultdict(lambda: collections.defaultdict(list)); skip = 0
    for f in open(reads).read().replace(",", "\n").split():
        G = collections.defaultdict(list)
        for x in rd(f):
            if x["region"] == "PHR": G[x["read"]].append((x["end"], x["chrom"], away(x)))
        R += [(f, r, x[0], y[0], x[2] == y[2], i, j) for r, v in G.items() for i, x in enumerate(v) for j, y in enumerate(v[i + 1:], i + 1) if x[1] != y[1]]
    K = list(rd(chk)); assert len(K) == len(R) and all(k["end_a"] == r[2] and k["end_b"] == r[3] for k, r in zip(K, R)), (len(K), len(R)); L = open(reads).read().replace(",", "\n").split(); use = collections.defaultdict(list)
    for k, r in zip(K, R):
        if level(k) == "certain" and arm(r[2]) != arm(r[3]): use[L.index(r[0]), r[1]].append(r[5:])
    twice, piece = ({(L[f], r) for f, r in s} for s in copies(L, use)); log(name, len(P), "pairs of arms, quarters", cut, len(R), "contacts")
    for k, r in zip(K, R):
        p = frozenset((arm(r[2]), arm(r[3])))
        if p not in cl: skip += 1; continue
        for g in ("all arms", "without the arms left out")[:1 + (not any(re.search(out, a) for a in p))]:
            for c in ("any", cl[p]) + ((gr[p],) if g == "all arms" else ()):
                l = level(k) if r[:2] not in piece else "one chromosome explains it"
                if l == "certain" and r[:2] in twice: continue
                for z in [l] + ["mates overlap"] * (r[:2] in piece) + ["certain, 9 extra edits"] * (l == "certain" and int(k["extra_edits"]) >= 9): C[g, c, z][r[:2]].append(r[4])
    log(name, "contacts between ends of the same arm or without a similarity:", skip); print("map", "arms", "similarity", "contacts_kind", "contacts", "same_direction_pct", "reads", "mean_over_reads_pct", "standard_error", sep="\t")
    for (g, c, z), v in sorted(C.items()): n = sum(map(len, v.values())); m = np.array([np.mean(x) for x in v.values()]); print(name, g, c, z, n, f"{100 * sum(map(sum, v.values())) / n:.2f}", len(m), f"{100 * m.mean():.2f}", f"{100 * m.std() / len(m) ** .5:.2f}", sep="\t")
def satellite(name, dom, fa, site, unit, checks, tabs):
    S = {}; P = collections.defaultdict(list); T = str.maketrans("ACGTN", "TGCAN"); rc = lambda s: s.translate(T)[::-1]; F, B = ({x[i:i + 11] for i in range(len(unit))} for x in (unit * 2, rc(unit) * 2)); assert not F & B
    for l in gzip.open(fa, "rt"):
        if l[0] == ">": h = l[1:].split()[0]; S[h] = []
        else: S[h].append(l.strip().upper())
    for h, v in S.items(): c, r = h.rsplit(":", 1); a = int(r.split("-")[0]) - 1; s = "".join(v); P[c].append((a, a + len(s), [a + m.start() for m in re.finditer(f"(?={site})", s)]))
    log(name, "cut sites in two units in a row:", (unit * 2).count(site), "cut sites per 10 kb of the ends:", round(1e4 * sum(len(x[2]) for v in P.values() for x in v) / sum(x[1] - x[0] for v in P.values() for x in v), 2))
    def site_at(c, a, b, st):
        for s, e, q in P[c]:
            if s <= a < e: i = bisect.bisect_left(q, a) if st == "+" else bisect.bisect_right(q, b) - 1; return 10 ** 6 if not 0 <= i < len(q) else abs(q[i] - (a if st == "+" else b))
        sys.exit(f"no end holds {c}:{a}-{b}")
    def strand(x):
        s = x["sequence"].upper(); n = len(s) - 10; f = sum(s[i:i + 11] in F for i in range(n)); b = sum(s[i:i + 11] in B for i in range(n)); v = "+" if f >= .15 * n and f > 5 * b else "-" if b >= .15 * n and b > 5 * f else "."
        return v if x["strand"] == "+" or v == "." else "-+"["-+".index(v) - 1]      # the table gives the sequence in the direction of the reference, here the direction as sequenced
    C = collections.defaultdict(collections.Counter)
    for chk, tab in zip(checks.split(","), tabs.split(","), strict=True):
        K = {k["read"]: (level(k), int(k["extra_edits"]) >= 9) for k in rd(chk)}; last = {}; n = 0
        for x in rd(tab):
            if x["region"] != "PHR": continue
            v = (site_at(x["chrom"], int(x["start"]), int(x["stop"]), x["strand"]), strand(x), away(x)); r = x["read"]
            if r not in last: last[r] = v; continue
            w = last.pop(r); z, nine = K[r]; n += 1; both = "." not in (v[1], w[1])
            for g in ["all"] + [z] + ["certain, 9 extra edits"] * (z == "certain" and nine):
                c = C[g]; c["contacts"] += 1; c["both on the satellite"] += both; c["same strand of the satellite"] += both and v[1] == w[1]; near = v[0] + w[0] <= 1000; c["within 1 kb of cut sites"] += near; c["within 1 kb, not both on the satellite"] += near and not both; c["same direction, within 1 kb, not both on the satellite"] += near and not both and v[2] == w[2]
        assert n == len(K) and not last, (n, len(K), len(last)); log(name, tab, n, "contacts")
    cols = ["contacts", "both on the satellite", "same strand of the satellite", "within 1 kb of cut sites", "within 1 kb, not both on the satellite", "same direction, within 1 kb, not both on the satellite"]; print("map", "contacts_kind", *(x.replace(" ", "_") for x in cols), sep="\t")
    for g, c in C.items(): print(name, g, *(c[x] for x in cols), sep="\t")
{"classes": classes, "satellite": satellite}[sys.argv[1]](*sys.argv[2:])
