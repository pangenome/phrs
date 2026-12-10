#!/usr/bin/env python3
"""Compare a rerun output with the published one, field by field; print every difference and a one-line verdict.
  het     hprc_heterolog_divergence JSON: integer fields exact; float fields within relative 1e-9 (d_gapcomp sums floats in
          imap_unordered order, so its last digits can depend on the order in which worker results arrive)
  curves  telomere_end_ratio_curves JSON: exact
  dup     duplicon_monophyly JSON: families exact, ignoring run metadata (time, host, paths, tool strings)
usage: final33_regress.py MODE RERUN PUBLISHED"""
import json, math, sys
mode, new, old = sys.argv[1:4]
A, B = json.load(open(new)), json.load(open(old))
IGN = {"generated", "host", "cwd", "tools", "wall_seconds", "wall_seconds_total", "max_rss_mb", "inputs", "path", "work_dir"}
diffs = []
def cmp(x, y, p, tol):
    if isinstance(x, dict) and isinstance(y, dict):
        for k in sorted(set(x) | set(y)):
            if mode == "dup" and (k in IGN or "wall" in k or "seconds" in k): continue
            if k not in x or k not in y: diffs.append(f"{p}/{k}: only in {'rerun' if k in x else 'published'}"); continue
            cmp(x[k], y[k], f"{p}/{k}", tol)
    elif isinstance(x, list) and isinstance(y, list):
        if len(x) != len(y): diffs.append(f"{p}: length {len(x)} vs {len(y)}"); return
        for i, (u, v) in enumerate(zip(x, y)): cmp(u, v, f"{p}[{i}]", tol)
    elif isinstance(x, float) or isinstance(y, float):
        if not (isinstance(x, (int, float)) and isinstance(y, (int, float))) or abs(x - y) > tol * max(abs(x), abs(y), 1e-300):
            diffs.append(f"{p}: {x!r} vs {y!r}")
    elif x != y:
        diffs.append(f"{p}: {str(x)[:200]!r} vs {str(y)[:200]!r}")
cmp(A, B, "", 1e-9 if mode == "het" else 0.0)
for d in diffs[:200]: print("DIFF", d)
print(f"{mode}: {len(diffs)} differences ({new} vs {old}) -> {'IDENTICAL' if not diffs else 'DIFFERENT'}")
