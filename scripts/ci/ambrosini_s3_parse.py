#!/usr/bin/env python3
"""Parse Additional Data File 3 (Master Duplicon Table) of Ambrosini et al. 2007 Genome Biol 8:R151 (PMC2323237,
gb-2007-8-7-r151-S3.pdf) from `pdftotext -bbox` word boxes, page by page.
Columns by x position: module id (x 60-90), query end (105-120), query start (145-165), query stop (195-215), length (240-265),
aligned target (295-300, 'Np:'/'Nq:' = Riethman subtelomere assembly of that end, coordinates from its telomeric end; 'chrN:' =
build 35), aligned start and stop (300-420, numbers), %IDeach (440-470), %IDavg (485-505), intra (530-540).
A module's query cell is centred on its aligned rows: with k aligned rows, k/2 above and k/2 below (k even) or (k-1)/2 above, one
on the query row and (k-1)/2 below (k odd), so the aligned rows between two query rows split as below(i) = above(i).
Check: %IDavg of each module = mean %IDeach of its aligned rows within 0.02.
usage: ambrosini_s3_parse.py S3_BBOX_HTML OUT_TSV"""
import re, sys, collections
html, out = sys.argv[1:3]
items = []
for pi, p in enumerate(re.findall(r"<page[^>]*>(.*?)</page>", open(html).read(), re.S)):
    words = sorted((float(b), float(a), t) for a, b, t in re.findall(r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="[\d.]+" yMax="[\d.]+">([^<]*)</word>', p))
    rows = collections.defaultdict(list); y0 = None  # a row = words within 0.6 pt of its first word (rows are >= 4 pt apart)
    for y, x, t in words:
        if y0 is None or y - y0 > 0.6: y0 = y
        rows[round(y0, 1)].append((x, t))
    ids = [(y, t) for y, r in rows.items() for x, t in r if 60 <= x < 90 and t.isdigit()]
    for y in sorted(rows):
        r = sorted(rows[y]); col = lambda lo, hi: [t for x, t in r if lo <= x < hi]
        if any(t in ("Master", "module") for x, t in r): continue  # page title and column header
        tgt = col(295, 300.9); q = col(105, 120)
        aln = None
        if tgt:
            nums = [t.strip("-") for t in col(301, 420) if t.strip("-").isdigit()]
            ie = col(440, 470)
            if len(ie) == 2 and all(t.isdigit() for t in ie) and len(ie[1]) == 2: ie = [ie[0] + "." + ie[1]]  # decimal point missing in the PDF text; checked against %IDavg
            if len(tgt) != 1 or len(nums) != 2 or len(ie) != 1: sys.exit(f"FATAL aligned row page {pi + 1} y {y}: {r}")
            aln = (tgt[0].rstrip(":"), int(nums[0]), int(nums[1]), float(ie[0]))
        if q:
            near = [t for yy, t in ids if abs(yy - y) <= 1.0]
            f = col(145, 165) + col(195, 215) + col(240, 265); av = col(485, 505); it = col(530, 540)
            if len(av) == 2 and all(t.isdigit() for t in av) and len(av[1]) == 2: av = [av[0] + "." + av[1]]
            if len(near) != 1 or len(f) != 3 or len(av) != 1 or len(it) != 1: sys.exit(f"FATAL query row page {pi + 1} y {y}: {r} ids {near}")
            items.append(("M", (int(near[0]), q[0], int(f[0]), int(f[1])), aln, float(av[0]), int(it[0])))
        elif aln: items.append(("A", aln))
mods = []; pend = []; prev = 0
for it in items:
    if it[0] == "A": pend.append(it[1]); continue
    above = len(pend) - prev
    if above < 0: sys.exit(f"FATAL negative rows above module {it[1][0]}")
    if mods: mods[-1]["aln"] += pend[:prev]
    mods.append({"q": it[1], "aln": pend[prev:] + ([it[2]] if it[2] else []), "avg": it[3], "intra": it[4]}); pend = []; prev = above
if len(pend) != prev: sys.exit(f"FATAL {len(pend)} trailing rows, expected {prev}")
mods[-1]["aln"] += pend
bad = [(m["q"][0], m["avg"], [x[3] for x in m["aln"]]) for m in mods if abs(sum(x[3] for x in m["aln"]) / len(m["aln"]) - m["avg"]) > 0.02]
ids = [m["q"][0] for m in mods]
print(f"modules {len(mods)} (ids {ids[0]}-{ids[-1]}, consecutive {ids == list(range(ids[0], ids[-1] + 1))}), aligned rows {sum(len(m['aln']) for m in mods)}; "
      f"modules whose mean %IDeach differs from %IDavg by > 0.02: {len(bad)}")
for b in bad[:30]: print("  ", b)
with open(out, "w") as o:
    o.write("module\tquery_end\tquery_start\tquery_stop\taligned_target\taligned_start\taligned_stop\tid_each\tid_avg\tintra\n")
    for m in mods:
        for t, s, e, i in m["aln"]: o.write(f"{m['q'][0]}\t{m['q'][1]}\t{m['q'][2]}\t{m['q'][3]}\t{t}\t{s}\t{e}\t{i}\t{m['avg']}\t{m['intra']}\n")
