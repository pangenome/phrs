#!/usr/bin/env python3
"""Per arm and distance bin the paralogous/allelic ratio of telomere_end_curves.json (stdin) as TSV (stdout): arm, from_kb, to_kb, ratio.
Bins without a ratio (no paralogous record) are dropped and counted on stderr."""
import json, sys
d = json.load(sys.stdin)
sys.stderr.write(f"n_files {d['n_files']}, arms {len(d['arms'])}\n")
print("arm", "from_kb", "to_kb", "ratio", sep="\t")
n = k = 0
for arm in sorted(d["arms"]):
    for b in d["arms"][arm]:
        n += 1
        if b.get("ratio") is None: continue
        k += 1; print(arm, b["from_kb"], b["to_kb"], repr(b["ratio"]), sep="\t")
sys.stderr.write(f"{n} bins, {k} with a ratio kept, {n - k} without a ratio dropped\n")
