#!/usr/bin/env python3
"""usage: split_names.py LIST P OUTPREFIX [DONE_TSV]  split flank names into P files OUTPREFIX.0..P-1, whole samples together
(a sample's BAM index is opened once), balanced by flank count; names already in DONE_TSV (column 1, header skipped) are left out."""
import sys, collections
lst, P, pre = sys.argv[1], int(sys.argv[2]), sys.argv[3]
done = {l.split("\t")[0] for l in open(sys.argv[4]).read().splitlines()[1:]} if len(sys.argv) > 4 else set()
names = [l.strip() for l in open(lst) if l.strip()]; by = collections.defaultdict(list)
for n in names:
    if n not in done: by[n.split("#")[0]].append(n)
parts = [[] for _ in range(P)]
for sm in sorted(by, key=lambda k: -len(by[k])): min(parts, key=len).extend(by[sm])
for i, p in enumerate(parts): open(f"{pre}.{i}", "w").write("\n".join(p) + "\n")
print(f"{len(names)} flanks, {len(done)} done, {sum(map(len, by.values()))} to scan, {len(by)} samples, parts {[len(p) for p in parts]}", file=sys.stderr)
