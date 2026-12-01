#!/usr/bin/env python3
"""For divergent windows (kmer_vs_paper_windows.py OUT.windows.tsv), read the target PAF of each flank (all flanks aligned onto it,
all-vs-all.1Mb.p95) and summarise the alignments of other chromosomes that overlap the window: number, best gap-compressed identity (gi:f),
best identity among those overlapping >= 3 kb, largest overlap; partner flanks = query flanks of other chromosomes with an alignment
overlapping >= 3 kb at gi >= 0.95 (the paper criteria), and how many of them are mash reference flanks of another sample.
Alignments where the flank is the query sit in other PAFs and are not read.
usage: kmer_window_aln.py WINDOWS.tsv PAF_DIR OUT.tsv REF_NAMES"""
import sys, gzip, re, collections, datetime
W, PD, OUT, RN = sys.argv[1:5]; REFS = {l.strip() for l in open(RN) if l.strip()}
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
win = collections.defaultdict(dict)
for l in open(W):
    f, i, k = l.rstrip("\n").split("\t")
    if f != "flank": win[f][int(i)] = k
log(f"{W}: {sum(map(len, win.values()))} windows in {len(win)} flanks; PAF dir {PD}")
o = open(OUT, "w"); o.write("flank\twindow\tclass\tn_other_aln\tbest_gi\tbest_gi_ov3kb\tmax_overlap\tother_chrs\tpartner_flanks\tpartner_in_ref\tpartner_ref_names\n"); npaf = 0
for f, ws in win.items():
    own = re.search(r"_(chr[0-9XY]+)_[pq]arm$", f).group(1); q = f.endswith("_qarm")
    iv = {i: ((500000 - (i + 1) * 5000, 500000 - i * 5000) if q else (i * 5000, i * 5000 + 5000)) for i in ws}
    st = {i: [0, None, None, 0, set(), set()] for i in ws}; sm = f.split("#")[0]
    with gzip.open(f"{PD}/hprcv2.1Mb.telo_500kb_trimmed.all-vs-{f.translate(str.maketrans(':@#-', '____'))}.paf.gz", "rt") as p:
        npaf += 1
        for l in p:
            c = l.split("\t"); ch = c[0].rsplit("_", 2)[-2]
            if ch == own: continue
            ts, te = int(c[7]), int(c[8]); gi = next(float(x[5:]) for x in c[12:] if x.startswith("gi:f:"))
            for i, (s, e) in iv.items():
                ov = min(te, e) - max(ts, s)
                if ov <= 0: continue
                r = st[i]; r[0] += 1; r[1] = max(r[1] or 0, gi); r[3] = max(r[3], ov); r[4].add(ch)
                if ov >= 3000: r[2] = max(r[2] or 0, gi)
                if ov >= 3000 and gi >= 0.95: r[5].add(c[0])
    for i, r in sorted(st.items()):
        o.write(f"{f}\t{i}\t{ws[i]}\t{r[0]}\t{r[1] or 'NA'}\t{r[2] or 'NA'}\t{r[3]}\t{','.join(sorted(r[4])) or '.'}\t{len(r[5])}\t{len(pr := [x for x in r[5] if x in REFS and x.split('#')[0] != sm])}\t{','.join(sorted(pr)) or '.'}\n")
o.close(); log(f"read {npaf} PAFs, wrote {OUT}")
