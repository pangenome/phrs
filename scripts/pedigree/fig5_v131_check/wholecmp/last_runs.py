#!/usr/bin/env python3
"""Where the runs whose other chromosome is closer (verdict `other` in Fig5_pedigree_runs.tsv) differ from the parent's own chromosome and from the other one.
Each run with 20 kb on each side is aligned (minimap2 2.28 -x asm5) to both copies of its own and of the other chromosome of the parent (first 30 Mb). For the
alignments that cover the whole run we count, inside the run, mismatched, inserted and deleted bases and the number of places, and keep per chromosome the one with the fewest differences.
usage (Slurm node): python3 last_runs.py RUN_TABLE TMP_DIR MINIMAP2 > last_runs.tsv   (log on stderr)"""
import collections, csv, importlib.util as u, re, subprocess as sp, sys
V = "/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132"; g = u.spec_from_file_location("x", V + "/wholecmp/scripts/runs_exact_match.py"); m = u.module_from_spec(g); g.loader.exec_module(m)
KEY = {"PAN011_to_PAN027": "pat", "PAN010_to_PAN027": "mat", "PAN027_to_PAN028": "kid"}; PAD, HEAD = 20000, 30000000
print("transmission", "run_id", "chrom", "start", "end", "compared_with", "copy", "differences", "places", "mismatched", "inserted", "deleted", "first_place", "last_place", sep="\t")
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if r["verdict"] != "other": continue
    t = KEY[r["transmission"]]; (Q, qi), (P, pi) = m.Q[t], m.T[t]; c = r["query"].split("#")[2].split(":")[0]; d = r["donor"].split("#")[2].split(":")[0]; a, b = map(int, r["query"].split(":")[1].split("-"))
    s0 = max(0, a - PAD); qn = next(n for n in qi if m.ch(n) == c); best = {}; n = 0
    open(sys.argv[2] + "/q.fa", "wb").write(b">q\n" + m.seq(Q, qi, qn, s0, b + PAD) + b"\n")
    with open(sys.argv[2] + "/t.fa", "wb") as f:
        for h in pi:
            if m.ch(h) in (c, d): f.write(b">" + h.encode() + b"\n" + m.seq(P, pi, h, 0, min(pi[h][0], HEAD)) + b"\n")
    p = sp.run([sys.argv[3], "-cx", "asm5", "--eqx", "-N", "50", "-p", "0.5", "-t", "8", sys.argv[2] + "/t.fa", sys.argv[2] + "/q.fa"], capture_output=True, text=True); assert p.returncode == 0, p.stderr
    for x in (l.split("\t") for l in p.stdout.splitlines()):
        qs, qe = int(x[2]) + s0, int(x[3]) + s0
        if qs > a or qe < b: continue
        n += 1; fw = x[4] == "+"; pos = qs if fw else qe; ev = []
        for k, o in re.findall(r"(\d+)([=XID])", next(y[5:] for y in x if y.startswith("cg:Z:"))):
            k = int(k); at = pos if fw else pos - (k if o != "D" else 0); pos += 0 if o == "D" else k if fw else -k
            if o != "=" and at < b and at + (k if o != "D" else 1) > a: ev.append((at, o, k))
        w = collections.Counter()
        for _, o, k in ev: w[o] += k
        row = (sum(w.values()), len(ev), w["X"], w["I"], w["D"], min(ev)[0] if ev else "NA", max(ev)[0] if ev else "NA"); side = "own" if m.ch(x[5]) == c else "other"
        if side not in best or row[:2] < best[side][1][:2]: best[side] = (x[5].split("#")[-1], row)
    print(r["transmission"], r["query"], "alignments over the whole run", n, file=sys.stderr)
    for side in ("own", "other"): print(r["transmission"], r["run_id"], c, a, b, side, best[side][0], *best[side][1], sep="\t")
