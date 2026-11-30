#!/usr/bin/env python3
"""Pick the reference flanks: per arm N_REF clean flanks of different samples (full length first), excluding the 28 flanks with a wrong join.
usage: kmer_pick_ref.py FAI EXCLUDE_TSV N_REF OUT_NAMES   EXCLUDE_TSV: sample#hap, chr, arm per line (the 28; matched on these three)
Seed 20261130. Log: flanks per arm, excluded flanks found, arms with fewer than N_REF samples."""
import sys, re, random, collections, datetime
FAI, EX, N, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
NAME = re.compile(r"^([^#]+#[^#]+)#([^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$")
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
ex = {tuple(l.rstrip("\n").split("\t")) for l in open(EX) if l.strip()}
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}; by = collections.defaultdict(list); hit = 0
for n, ln in L.items():
    m = NAME.match(n); sm = m.group(1); a = m.group(5) + ("p" if m.group(6) == "parm" else "q")
    if (sm, m.group(5), m.group(6)) in ex: hit += 1; continue
    by[a].append((n, sm, ln))
log(f"{len(L)} flanks, {hit} excluded flanks matched (expected {len(ex)})")
random.seed(20261130); sel = []
for a, v in sorted(by.items()):
    mx = max(x[2] for x in v); full = [x for x in v if x[2] >= 0.99 * mx]; random.shuffle(full); used = set(); pick = []
    for n, sm, ln in full:
        if sm.split("#")[0] not in used: pick.append(n); used.add(sm.split("#")[0])
        if len(pick) == N: break
    if len(pick) < N: log(f"WARNING {a}: only {len(pick)} samples among {len(full)} full-length flanks")
    sel += pick; log(f"{a}: {len(v)} clean flanks, {len(pick)} references")
open(OUT, "w").write("\n".join(sel) + "\n"); log(f"wrote {OUT}: {len(sel)} reference flanks")
