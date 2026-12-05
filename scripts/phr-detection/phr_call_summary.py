#!/usr/bin/env python3
"""Summary of a PHR call (find-multichr-regions-incremental.py): flanks, PHRs, fraction, arms with PHRs, median length, PHRs that
reach the flank edge, and how the stopping rule shapes the PHRs, from the per-window table of the same call: PHRs that contain
failed windows between two passing windows (internal gaps, 5-15 kb), number of such gaps, and PHRs whose first windows next to the
telomere failed (telomere-side starts). Windows are ordered by distance from the telomere; a PHR spans the windows with
dist_from_telomere < PHR length.
usage: phr_call_summary.py CALLS_TSV PER_WINDOW_TSV FLANK_LEN"""
import csv, collections, statistics as st, sys

calls, pw, flen = sys.argv[1], sys.argv[2], int(sys.argv[3])
L = {}; end = {}
for r in csv.DictReader(open(calls), delimiter="\t"):
    L[r["seq"]] = 0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"])
    end[r["seq"]] = r["self_chr"] + "_" + r["arm"][0]
phr = {k: v for k, v in L.items() if v > 0}
win = collections.defaultdict(list)
for r in csv.DictReader(open(pw), delimiter="\t"):
    k = r["seq"]
    if k in phr and int(r["dist_from_telomere"]) < phr[k]:
        win[k].append((int(r["dist_from_telomere"]), r["passes_threshold"] == "True"))
gap_phr = 0; gaps = 0; gap_len = collections.Counter(); start = collections.Counter(); bad = 0
for k, w in win.items():
    w.sort(); ok = [p for _, p in w]
    if len(w) != phr[k] // 5000 or not ok[-1]: bad += 1
    first = ok.index(True)
    if first: start[first * 5] += 1
    runs = []; n = 0
    for p in ok[first:]:
        if p:
            if n: runs.append(n)
            n = 0
        else: n += 1
    if runs: gap_phr += 1; gaps += len(runs); gap_len.update(x * 5 for x in runs)
print(f"calls {calls}\nflanks {len(L)}, PHRs {len(phr)} ({100 * len(phr) / len(L):.2f}%), arms with PHRs {len({end[k] for k in phr})}, "
      f"median length {st.median(phr.values()) / 1e3:.1f} kb, PHRs at the {flen / 1e3:.0f} kb flank edge {sum(v >= flen for v in phr.values())}")
print(f"PHRs whose windows do not tile the PHR or do not end with a pass (should be 0): {bad}; PHRs without per-window rows: {len(phr) - len(win)}")
print(f"PHRs with internal gaps {gap_phr}, gaps {gaps}, gap lengths kb {dict(sorted(gap_len.items()))}")
print(f"PHRs starting with failed windows at the telomere {sum(start.values())}, lengths kb {dict(sorted(start.items()))}")
