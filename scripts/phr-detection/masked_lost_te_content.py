#!/usr/bin/env python3
"""Transposable-element content of the PHRs lost when satellites, interstitial telomeric repeats and transposable elements
are masked (Methods, repeat-masked PHR calls, R1-M8). A PHR of the final call is lost when the masked call (skip rule) has
no PHR on that flank. For every final PHR, TE fraction = bp of the PHR interval [region_start, region_end) covered by the
union of `te` rows of the flank repeat mask (flank_repeat_mask.py output, flank coordinates, 0-based half-open) / PHR length.
Prints the median TE fraction of the lost PHRs per arm (arms with >= 10 lost), of all lost PHRs, and of the kept PHRs.
usage: masked_lost_te_content.py FINAL_CALLS_TSV MASKED_CALLS_TSV REPMASK_TSV_GZ [OUT_TSV]"""
import collections, gzip, statistics as st, sys, time
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
fin_f, msk_f, rm_f = sys.argv[1:4]; out_f = sys.argv[4] if len(sys.argv) > 4 else None
log(f"inputs final {fin_f}, masked {msk_f}, repeat mask {rm_f}, out {out_f}")
def calls(f):
    d = {}
    for i, l in enumerate(open(f)):
        x = l.rstrip("\n").split("\t")
        if i == 0:
            if x[:5] != ["seq", "arm", "self_chr", "region_start", "region_end"]: sys.exit(f"FATAL header {x} in {f}")
            continue
        d[x[0]] = None if x[3] == "." else (int(x[3]), int(x[4]), x[2] + x[1][0])
    return d
fin, msk = calls(fin_f), calls(msk_f)
if set(fin) != set(msk): sys.exit(f"FATAL flank sets differ: {len(set(fin) ^ set(msk))} names")
phr = {n: v for n, v in fin.items() if v}
lost = {n for n in phr if msk[n] is None}
log(f"flanks {len(fin)}, final PHRs {len(phr)}, masked PHRs {sum(v is not None for v in msk.values())}, lost {len(lost)}, gained {sum(1 for n, v in msk.items() if v and not fin[n])}")
te = collections.defaultdict(list); nrow = nte = 0
with gzip.open(rm_f, "rt") as fh:
    for l in fh:
        n, s, e, c = l.rstrip("\n").split("\t"); nrow += 1
        if c == "te" and n in phr: te[n].append((int(s), int(e))); nte += 1
log(f"repeat-mask rows {nrow}, te rows on PHR flanks {nte}, PHR flanks with >= 1 te row {len(te)}")
def frac(n):
    s, e, _ = phr[n]; cur, tot = s, 0
    for a, b in sorted(te.get(n, [])):
        a, b = max(a, cur), min(b, e)
        if b > a: tot += b - a; cur = b
    return tot / (e - s)
F = {n: frac(n) for n in phr}
by = collections.defaultdict(list)
for n in lost: by[phr[n][2]].append(F[n])
for arm, v in sorted(by.items(), key=lambda kv: -len(kv[1])):
    if len(v) >= 10: print(f"lost {arm}\tn {len(v)}\tTE median {st.median(v):.4f}")
big = {a for a, v in by.items() if len(v) >= 100}
print(f"lost on {sorted(big)}\tn {sum(len(by[a]) for a in big)}")
print(f"lost, other arms\tn {sum(len(v) for a, v in by.items() if a not in big)}\tTE median {st.median([x for a, v in by.items() if a not in big for x in v]):.4f}")
print(f"lost, all\tn {len(lost)}\tTE median {st.median([F[n] for n in lost]):.4f}")
print(f"kept\tn {len(phr) - len(lost)}\tTE median {st.median([F[n] for n in phr if n not in lost]):.4f}")
if out_f:
    with open(out_f, "w") as o:
        o.write("flank\tarm\tphr_start\tphr_end\tlost\tte_fraction\n")
        for n in sorted(phr): o.write(f"{n}\t{phr[n][2]}\t{phr[n][0]}\t{phr[n][1]}\t{int(n in lost)}\t{F[n]:.6f}\n")
log("done")
