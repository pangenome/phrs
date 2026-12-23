#!/usr/bin/env python3
"""Final tables of the direct scan (no FastGA, no mapping filter) from its 2 kb window profiles (direct_profile.py).
Rule: at least 5 windows of 2 kb in a row, each with at most 1 difference to another parental chromosome and at least 3 to both copies of the own
chromosome (or without a full alignment to them). usage: direct_tables.py OUT_DIR
Out: direct_scan.runs.tsv      runs of the three transmissions
     direct_scan.implants.tsv  the implanted exchanges (implant.py, direct_implant.sbatch) and whether a run overlaps them, runs elsewhere as chrom rows with donor "none"
     direct_scan.implants_ends.tsv  the same for the exchanges between the last 500 kb of the other autosomal arms (ENDS=1 IDIR=implants_ends)
     direct_scan.unjudged.tsv  kb of the profiled windows without a full alignment to any parental chromosome, by content (N, sequence) and place"""
import collections, csv, glob, importlib.util as u, os, sys
V = "/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/"; D = V + "direct/"; OUT = sys.argv[1]; W, MINW = 2000, 5
g = u.spec_from_file_location("x", V + "scripts/runs_exact_match.py"); m = u.module_from_spec(g); g.loader.exec_module(m)
def runs(f):
    ok = collections.defaultdict(list); R = []
    for r in csv.DictReader(open(f), delimiter="\t"):
        s, o = r["same_differences"], r["other_differences"]
        if o != "NA" and int(o) <= 1 and (s == "NA" or int(s) >= 3): ok[m.ch(r["query"])].append((int(r["start"]), m.ch(r["other_seq"])))
    for c, w in ok.items():
        w.sort(); g = []
        for x in w + [(1 << 60, "")]:
            if g and x[0] - g[-1][0] > W:
                if len(g) >= MINW: R.append((c, g[0][0], g[-1][0] + W, len(g), ",".join(f"{k}:{n}" for k, n in collections.Counter(y[1] for y in g).most_common())))
                g = []
            g.append(x)
    return R
hit = lambda r, x: r[0] == x["chrom"] and r[1] < int(x["end"]) and r[2] > int(x["start"])
with open(f"{OUT}/direct_scan.runs.tsv", "w") as f:
    print("transmission", "chrom", "start", "end", "windows", "donor_windows", sep="\t", file=f)
    for t in ("pat", "mat", "kid"):
        R = runs(f"{D}{t}.windows.tsv"); print(t, "runs", R)
        for r in R: print(t, *r, sep="\t", file=f)
for I in ("implants", "implants_ends"):
    S = collections.defaultdict(lambda: [0, 0, 0])
    with open(f"{OUT}/direct_scan.{I}.tsv", "w") as f:
        print("transmission", "length", "chrom", "start", "end", "donor", "differences_replaced", "found", sep="\t", file=f)
        for p in sorted(glob.glob(f"{D}{I}/*.truth.tsv")):
            t, L = os.path.basename(p).split(".")[:2]; T = list(csv.DictReader(open(p), delimiter="\t")); R = runs(p.replace("truth", "windows"))
            for x in T: h = int(any(hit(r, x) for r in R)); S[int(L)][0] += 1; S[int(L)][1] += h; print(t, L, x["chrom"], x["start"], x["end"], x["donor"], x["differences_replaced"], h, sep="\t", file=f)
            for r in R:
                if not any(hit(r, x) for x in T): S[int(L)][2] += 1; print(t, L, *r[:3], "none", "NA", "NA", sep="\t", file=f)
    print(I, "implants, found, runs elsewhere", {L: (*z, f"{100 * z[1] / z[0]:.1f}%") for L, z in sorted(S.items())})
with open(f"{OUT}/direct_scan.unjudged.tsv", "w") as f:
    print("transmission", "place", "content", "kb", sep="\t", file=f)
    for t in ("pat", "mat", "kid"):
        Q, qi = m.Q[t]; T = collections.Counter()
        for r in csv.DictReader(open(f"{D}{t}.windows.tsv"), delimiter="\t"):
            if r["same_differences"] == r["other_differences"] == "NA":
                c = m.ch(r["query"]); z = m.seq(Q, qi, r["query"], int(r["start"]), int(r["start"]) + W); T["acrocentric chromosomes" if c in ("chr13", "chr14", "chr15", "chr21", "chr22") else c if c == "chrX" else "other chromosomes", "N" if z.upper().count(b"N") > 1000 else "sequence"] += W // 1000
        print(t, dict(T)); [print(t, *k, n, sep="\t", file=f) for k, n in sorted(T.items())]
