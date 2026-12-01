#!/usr/bin/env python3
"""Alignment-free PHR call on the 5 Mb flanks, in rounds. Only the windows the stop rule needs are compared with the 5 Mb reference.
usage: kmer5m_next.py FAI5 NAMES_MAP RDIR ROUND MINREF K500_CHUNK.ref.tsv...
  ROUND > 0: write RDIR/rROUND/query.tsv (flank, window) with the windows to compare next, print their number on stdout.
  ROUND = 0: write RDIR/combined.ref.tsv (one row per window the call uses, kmer_reduce.py ref format, 5 Mb names) for kmer_phr_call.py.
Inputs: NAMES_MAP = 5 Mb name, 500 kb name per line; K500 chunks = the 500 kb run (windows 0-99 vs the 500 kb reference, with the arms column);
RDIR/r*/query.tsv and RDIR/r*/out/*.ref.tsv = earlier rounds (windows vs the 5 Mb reference). A queried window without a row (dropped for N) fails.
Window status: compared with the 5 Mb reference -> that result; else a pass at 500 kb is final (more reference windows only add hits);
else (a 500 kb fail, or a window past 500 kb) it must be compared. Pass = another chromosome in >= MINREF reference flanks at d <= 0.05.
Walk from the telomere (stop after 4 consecutive failures); at the first window that must be compared, ask for the windows that must be
compared among the next B (5 within 500 kb, 100 past it) and stop the walk of that flank for this round."""
import sys, re, glob, os, collections, datetime
FAI5, MAP, RDIR, ROUND, MINREF = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); K500 = sys.argv[6:]
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
P = re.compile(r"^(.+_(chr[0-9XY]+)_[pq]arm)\|(\d+)\|\d+$")
def passes(c, ch):
    if len(c) != 6: raise SystemExit(f"FATAL row without the arms column: {c[0]}")
    return c[5] != "." and any(a[:-1] != ch and int(n) >= MINREF for a, n in (x.rsplit(":", 1) for x in c[5].split(",")))
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI5)}
to5 = {b: a for a, b in (l.rstrip("\n").split("\t") for l in open(MAP)) if a in L}
log(f"FAI5 {FAI5}: {len(L)} flanks; map {MAP}: {len(to5)} 500 kb names with a 5 Mb flank; round {ROUND}; min reference flanks {MINREF}; {len(K500)} 500 kb chunk files")
p500 = collections.defaultdict(dict); r500 = collections.defaultdict(dict); skip = set()
for f in K500:
    for l in open(f):
        if l.startswith("window\t"): continue
        c = l.rstrip("\n").split("\t"); m = P.match(c[0])
        if m.group(1) not in to5: skip.add(m.group(1)); continue
        fl = to5[m.group(1)]; i = int(m.group(3)); p500[fl][i] = passes(c, m.group(2)); r500[fl][i] = [f"{fl}|{i}|{i * 5000}"] + c[1:]
full = collections.defaultdict(dict); rfull = collections.defaultdict(dict); nq = 0
for qf in sorted(glob.glob(f"{RDIR}/r*/query.tsv")):
    r = int(os.path.basename(os.path.dirname(qf))[1:])
    if ROUND and r >= ROUND: continue
    q = [tuple(l.split()[:2]) for l in open(qf) if l.strip()]; nq += len(q)
    outs = glob.glob(f"{os.path.dirname(qf)}/out/*.ref.tsv"); got = 0
    for f in outs:
        for l in open(f):
            if l.startswith("window\t"): continue
            c = l.rstrip("\n").split("\t"); m = P.match(c[0]); fl, i = m.group(1), int(m.group(3))
            full[fl][i] = passes(c, m.group(2)); rfull[fl][i] = c; got += 1
    for fl, i in q: full[fl].setdefault(int(i), False)
    log(f"round {r}: {len(q)} windows queried, {len(outs)} output files, {got} rows")
log(f"500 kb: {len(p500)} flanks ({len(skip)} 500 kb flanks without a 5 Mb flank skipped); 5 Mb reference: {nq} windows compared in earlier rounds")
need = []; done = 0
for fl in sorted(L):
    nw = (L[fl] - 5000) // 5000 + 1; fail = 0; i = 0
    while i < nw:
        st = full[fl].get(i, True if p500[fl].get(i) else None)
        if st is None:
            B = 5 if i < 100 else 100
            need += [(fl, j) for j in range(i, min(i + B, nw)) if j not in full[fl] and not p500[fl].get(j)]; break
        fail = 0 if st else fail + 1
        if fail >= 4: break
        i += 1
    else: done += 1
    if fail >= 4: done += 1
if ROUND:
    os.makedirs(f"{RDIR}/r{ROUND}/out", exist_ok=True)
    with open(f"{RDIR}/r{ROUND}/query.tsv", "w") as o:
        for fl, j in need: o.write(f"{fl}\t{j}\n")
    log(f"round {ROUND}: {len(need)} windows to compare in {len({x[0] for x in need})} flanks; {done} flanks finished")
    print(len(need))
else:
    if need: raise SystemExit(f"FATAL {len(need)} windows still need the 5 Mb reference")
    n = 0
    with open(f"{RDIR}/combined.ref.tsv", "w") as o:
        o.write("window\town_best\tother_arm\tother_best\tn_arms\tarms\n")
        for fl in sorted(L):
            for i in sorted(set(r500[fl]) | set(rfull[fl])):
                o.write("\t".join(rfull[fl][i] if i in rfull[fl] else r500[fl][i]) + "\n"); n += 1
    log(f"all {len(L)} flanks finished; wrote {RDIR}/combined.ref.tsv ({n} window rows)")
