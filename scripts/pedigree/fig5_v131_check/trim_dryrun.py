#!/usr/bin/env python3
"""Dry run of g1_apply_all.py --trim-to-error on all kept pieces of one person: no FASTA written, every piece tried.

usage: trim_dryrun.py NORM_DIR SAMPLE RUN_DIR ANCHOR VOTE KEEP_TXT WFA2_GLOBAL OUT_TSV
Runs the selection code of g1_apply_all.py (same accepted and kept pieces), then trim() on each kept piece; a piece whose
trim exits is listed with status ERROR and the message (the real apply step would stop there). out: trim table + errors.
"""
import gzip, os, sys
na, sm, rd, ar, vr, kp, mm, out = sys.argv[1:9]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "g1_apply_all.py")).read()
sys.argv = ["g1_apply_all.py", na, sm, rd, ar, vr, "/nonexistent_out", kp, "--trim-to-error", mm]
g = {"__file__": os.path.join(os.path.dirname(os.path.abspath(__file__)), "g1_apply_all.py"), "__name__": "dryrun"}
exec(src[:src.index("os.makedirs(out, exist_ok=True)")], g)
keep = g["keep"]; seqs = {}
for h in (1, 2):
    name, parts = None, []
    with gzip.open(f"{na}/{sm}#{h}.fa.gz", "rt") as f:
        for l in f:
            if l.startswith(">"):
                if name: seqs[name] = "".join(parts)
                name, parts = l[1:].split()[0], []
            else: parts.append(l.strip())
    seqs[name] = "".join(parts)
err = []
for a in sorted(keep, key=lambda a: (a["contig"], a["start"])):
    try: g["trim"](a, seqs[a["contig"]])
    except SystemExit as e: err.append(f"{a['locus']}\t{a['contig']}\t{a['error']}\t{a['start']}\t{a['end']}\t{e}")
with open(out, "w") as o:
    o.write("\n".join(g["TRIM"]) + "\n")
    for e in err: o.write("ERROR\t" + e + "\n")
import collections
print(f"{sm}: {len(keep)} kept pieces; " + " ".join(f"{k} {v}" for k, v in collections.Counter(l.split("\t")[10] for l in g["TRIM"]).items()) + f"; errors {len(err)}", file=sys.stderr)
for e in err: print("ERROR " + e, file=sys.stderr)
