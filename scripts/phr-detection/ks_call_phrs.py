#!/usr/bin/env python3
"""PHR call from KaryoScope chromosome labels (HKS_human_CHM13_v2 smoothed BED), one row per flank.
usage: ks_call_phrs.py OUT_TSV BED [BED ...]     (BED = *.chromosome.smoothed.bed of all chunks)
Flank name: SAMPLE#HAP#CONTIG:START-END_chrN_(parm|qarm); the p-arm telomere is at offset 0, the q-arm telomere at the flank end.
Window = 5 kb from the telomere. Label classes: 'novel' = no CHM13 k-mer (not counted); own = chrN of the flank; shared = any other chrN
or an internal-node label (autosome, acrocentric, submetacentric, metacentric, categorized, sex: k-mers on several chromosomes).
A window passes at threshold T when shared bp / labelled bp >= T (labelled = not novel; no labelled bp = fail). The scan goes from the telomere
and stops after 4 consecutive failed windows; ks_len = end of the last passing window (0 = none).
out columns: seq, flank_len, then for T in 0.5, 0.25, 0.1: ks_len_T, first_window_pass_T."""
import re, sys, collections, datetime
OUT, BEDS = sys.argv[1], sys.argv[2:]
W = 5000; TS = (0.5, 0.25, 0.1); NODES = {"autosome", "acrocentric", "submetacentric", "metacentric", "categorized", "sex"}
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
iv = collections.defaultdict(list)  # seq -> [(start, end, label)]
n = 0
for b in BEDS:
    for l in open(b):
        s, a, e, lab = l.rstrip("\n").split("\t")[:4]; iv[s].append((int(a), int(e), lab)); n += 1
    log(f"read {b}: {n} intervals so far, {len(iv)} flanks")
rows = []; classes = collections.Counter()
for s, v in iv.items():
    m = re.search(r"_(chr[0-9XY]+)_(parm|qarm)$", s); own, arm = m.group(1), m.group(2)
    L = max(e for _, e, _ in v); v.sort(); res = []
    # bp per window: (labelled, shared)
    nw = (L + W - 1) // W; lab = [0] * nw; sh = [0] * nw
    for a, e, l in v:
        classes[l if l in NODES or l == "novel" else ("own" if l == own else "other_chr")] += e - a
        if l == "novel": continue
        shared = l != own
        for w in range(a // W, (e - 1) // W + 1):
            o = min(e, (w + 1) * W) - max(a, w * W); lab[w] += o; sh[w] += o if shared else 0
    # window k from the telomere: p arm = bin k; q arm = bin counted from the end (last bin may be shorter than 5 kb: bins are cut from the end)
    if arm == "qarm":
        lab = [0] * nw; sh = [0] * nw
        for a, e, l in v:
            if l == "novel": continue
            ra, re_ = L - e, L - a  # distance from the telomere
            for w in range(ra // W, (re_ - 1) // W + 1):
                o = min(re_, (w + 1) * W) - max(ra, w * W); lab[w] += o; sh[w] += o if l != own else 0
    for T in TS:
        end = 0; fails = 0; first = False
        for w in range(nw):
            ok = lab[w] > 0 and sh[w] / lab[w] >= T
            if w == 0: first = ok
            if ok: end = (w + 1) * W; fails = 0
            else:
                fails += 1
                if fails == 4: break
        res += [min(end, L), int(first)]
    rows.append((s, L, *res))
with open(OUT, "w") as f:
    f.write("seq\tflank_len\t" + "\t".join(f"{c}_{t}" for t in TS for c in ("ks_len", "first_win")) + "\n")
    for r in sorted(rows): f.write("\t".join(map(str, r)) + "\n")
log(f"wrote {OUT}: {len(rows)} flanks; bp per class: {dict(classes)}")
