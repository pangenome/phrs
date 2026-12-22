#!/usr/bin/env python3
"""Sums the numeric columns of the chunk tables of an array job over the rows with the same first KEYS columns.
usage: sum_tables.py OUT.tsv.xz KEYS CHUNK.tsv ..."""
import lzma, sys
out, k, files = sys.argv[1], int(sys.argv[2]), sys.argv[3:]; T = {}; head = n = None; rows = 0
for f in files:
    with open(f) as h:
        x = next(h).rstrip("\n"); head = head or x
        if x != head: sys.exit(f"FATAL header of {f}")
        for l in h:
            c = l.rstrip("\n").split("\t"); z = T.setdefault(tuple(c[:k]), [0] * (len(c) - k)); rows += 1
            for i, v in enumerate(c[k:]): z[i] += float(v) if "." in v else int(v)
with lzma.open(out, "wt", preset=9) as o:
    o.write(head + "\n")
    for key, z in sorted(T.items(), key=lambda t: (t[0][0], int(t[0][1]), *t[0][2:])): o.write("\t".join(key) + "\t" + "\t".join(f"{v:.6f}" if isinstance(v, float) else str(v) for v in z) + "\n")
print(f"{len(files)} files, {rows} rows, {len(T)} rows after the sum")
