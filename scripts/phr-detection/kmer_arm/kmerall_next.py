#!/usr/bin/env python3
"""All-vs-all alignment-free PHR call at 500 kb, in rounds: each needed 5 kb window is compared with every window of every flank.
usage: kmerall_next.py FAI PRED_CALL RDIR ROUND NPARTS MINCOUNT
  ROUND > 0: write RDIR/rROUND/query.tsv (flank, window) with the windows to compare next and print their number.
  ROUND = 0: write RDIR/combined.ref.tsv (window, NA, NA, NA, n_arms, arms) for kmer_phr_call.py with rule paperN.
Rule (paper): a window passes when at least 2 chromosomes (its own counts as one) each have >= MINCOUNT distinct flanks with a window within mash
distance 0.05 (the query flank itself excluded). Walk from the telomere, stop after 4 consecutive failures.
Round 1 compares windows 0 .. max(paper end, reference-mash end)/5 kb + 5 of every flank (PRED_CALL = kmer_phr_call.py output, used only to
choose windows); later rounds add the next 10 windows of each flank whose walk reaches a window not yet compared.
Round outputs: RDIR/r*/out/q{chunk}_p{part}.tsv (kmer_reduce_all.py); parts are disjoint sets of target flanks, so counts add.
A compared window without a row (dropped for N) fails. Every chunk must have all NPARTS outputs."""
import sys, re, glob, os, collections, datetime
FAI, PRED, RDIR, ROUND, NP, MC = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
P = re.compile(r"^(.+_(chr[0-9XY]+)_[pq]arm)\|(\d+)\|\d+$")
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
log(f"FAI {FAI}: {len(L)} flanks; round {ROUND}; parts {NP}; min count {MC}")
cnt = collections.defaultdict(dict)  # flank -> window -> Counter(arm -> flanks)
for qf in sorted(glob.glob(f"{RDIR}/r*/query.tsv")):
    rd = os.path.dirname(qf); r = int(os.path.basename(rd)[1:])
    if ROUND and r >= ROUND: continue
    q = [l.split()[:2] for l in open(qf) if l.strip()]
    outs = sorted(glob.glob(f"{rd}/out/q*_p*.tsv")); chunks = collections.Counter(os.path.basename(f).split("_")[0] for f in outs)
    bad = [c for c, k in chunks.items() if k != NP]
    if bad: raise SystemExit(f"FATAL round {r}: chunks without all {NP} parts: {bad[:5]}")
    for f in outs:
        for l in open(f):
            w, a = l.rstrip("\n").split("\t")
            if w == "window": continue
            m = P.match(w); c = cnt[m.group(1)].setdefault(int(m.group(3)), collections.Counter())
            if a != ".": c.update({x.rsplit(":", 1)[0]: int(x.rsplit(":", 1)[1]) for x in a.split(",")})
    for fl, i in q: cnt[fl].setdefault(int(i), collections.Counter())
    log(f"round {r}: {len(q)} windows queried, {len(chunks)} chunks x {NP} parts")
def passes(c):
    ch = collections.Counter()
    for a, n in c.items(): ch[a[:-1]] += n
    return sum(1 for v in ch.values() if v >= MC) >= 2  # as find-multichr-regions-incremental.py: own chromosome counts, not required
need = []; done = 0
pred = {}
if ROUND == 1:
    for l in open(PRED):
        c = l.rstrip("\n").split("\t")
        if c[0] == "flank": h = {k: i for i, k in enumerate(c)}; continue
        e = max(int(x) if x not in (".", "NA") else 0 for x in (c[h["mash_end"]], c[h["paper_end"]])); pred[c[0]] = e // 5000 + 5
    miss = [fl for fl in L if fl not in pred]
    if miss: raise SystemExit(f"FATAL {len(miss)} flanks without a prediction, e.g. {miss[:2]}")
for fl in sorted(L):
    nw = (L[fl] - 5000) // 5000 + 1
    if ROUND == 1: need += [(fl, j) for j in range(min(nw, pred[fl] + 1))]; continue
    fail = 0
    for i in range(nw):
        if i not in cnt[fl]: need += [(fl, j) for j in range(i, min(i + 10, nw)) if j not in cnt[fl]]; break
        fail = 0 if passes(cnt[fl][i]) else fail + 1
        if fail >= 4: done += 1; break
    else: done += 1
if ROUND:
    os.makedirs(f"{RDIR}/r{ROUND}/out", exist_ok=True)
    with open(f"{RDIR}/r{ROUND}/query.tsv", "w") as o:
        for fl, j in need: o.write(f"{fl}\t{j}\n")
    log(f"round {ROUND}: {len(need)} windows to compare in {len({x[0] for x in need})} flanks; {done} flanks finished")
    print(len(need))
else:
    if need: raise SystemExit(f"FATAL {len(need)} windows still to compare")
    n = 0
    with open(f"{RDIR}/combined.ref.tsv", "w") as o:
        o.write("window\town_best\tother_arm\tother_best\tn_arms\tarms\n")
        for fl in sorted(L):
            for i, c in sorted(cnt[fl].items()):
                o.write(f"{fl}|{i}|{i * 5000}\tNA\tNA\tNA\t{len(c)}\t{','.join(f'{a}:{v}' for a, v in sorted(c.items())) or '.'}\n"); n += 1
    log(f"all {len(L)} flanks finished; wrote {RDIR}/combined.ref.tsv ({n} window rows)")
