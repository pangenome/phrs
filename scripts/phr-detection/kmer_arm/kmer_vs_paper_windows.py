#!/usr/bin/env python3
"""Why the mash and paper PHR calls differ, window by window, for the flanks where they differ.
usage: kmer_vs_paper_windows.py CALL.tsv PAPER_PER_WINDOW.tsv SELF.tsv.gz OUT_PREFIX CHUNK.ref.tsv...
CALL.tsv: kmer_phr_call.py output (D 0.05). PAPER_PER_WINDOW: find-multichr-regions-incremental.py --per-window-output of the paper
caller on all 18,827 flanks (w500all, regions = paper for 18,821). SELF: kmer_reduce.py self output (dup_best, dup_idx, dup_n per window).
Divergent window = a window scanned by both where one passes and the other fails. Classes:
 mash pass, paper fail: paper_no_alignment (n_chrs 0: no chromosome with >= 5 alignments, own included), paper_own_only (only the own chromosome
 has >= 5 alignments); suffix _tandem when the window has >= 3 copies in its own flank at mash d <= 0.05 (dup_n >= 3).
 paper pass, mash fail: mash_no_hit (no reference window <= 0.05, own arm included), mash_own_only (own arm <= 0.05, no other chromosome).
Out: OUT.windows.tsv (every divergent window: flank, index, class), OUT.flanks.tsv (per flank: diff, divergent windows by class, main class, first divergent window details), OUT.classes.tsv (counts)."""
import sys, re, gzip, collections, datetime
CALL, PW, SELF, OUT = sys.argv[1:5]; FILES = sys.argv[5:]
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
P = re.compile(r"^(.+_(chr[0-9XY]+)_(p|q)arm)\|(\d+)\|\d+$")
log(f"call {CALL}, paper per-window {PW}, self {SELF}, out {OUT}, {len(FILES)} chunk files")
calls = {}
for l in open(CALL):
    c = l.rstrip("\n").split("\t")
    if c[0] == "flank": h = {k: i for i, k in enumerate(c)}; continue
    if int(c[h["diff_bp"]]) > 0: calls[c[0]] = c
log(f"{len(calls)} flanks with a range difference")
mash = collections.defaultdict(dict)
for f in FILES:
    for l in open(f):
        c = l.rstrip("\n").split("\t"); m = P.match(c[0])
        if not m or m.group(1) not in calls: continue
        ch = m.group(2)  # pass rule of kmer_phr_call.py: arms column if present, else closest other arm (same chromosome only with a third arm in n_arms)
        if len(c) == 6: oth = c[5] != "." and any(x.split(":")[0][:-1] != ch for x in c[5].split(","))
        else: oth = c[3] != "NA" and float(c[3]) <= 0.05 and (c[2][:-1] != ch or int(c[4]) >= (3 if c[1] != "NA" else 2))
        mash[m.group(1)][int(m.group(4))] = (c[1] != "NA", bool(oth), c[2], c[3])
selfd = collections.defaultdict(dict)
for l in gzip.open(SELF, "rt"):
    c = l.rstrip("\n").split("\t"); m = P.match(c[0])
    if m and m.group(1) in calls: selfd[m.group(1)][int(m.group(4))] = int(c[3]) if c[3] != "NA" else 0
paper = collections.defaultdict(dict)
for l in open(PW):
    c = l.rstrip("\n").split("\t")
    if c[0] == "seq" or c[0] not in calls: continue
    i = int(c[5]) // 5000; paper[c[0]][i] = (c[10] == "True", int(c[6]), c[8])
log(f"loaded: mash windows for {len(mash)} flanks, self for {len(selfd)}, paper windows for {len(paper)}")
ow = open(OUT + ".windows.tsv", "w"); ow.write("flank\twindow\tclass\n")
tot = collections.Counter(); byarm = collections.defaultdict(collections.Counter); main_n = collections.Counter()
with open(OUT + ".flanks.tsv", "w") as o:
    o.write("flank\tarm\tmash_start\tmash_end\tpaper_start\tpaper_end\tdiff_bp\tn_divergent\tclasses\tmain_class\tfirst_window_kb\tfirst_class\tpaper_chrs\tmash_other_arm\tmash_other_d\tself_copies\n")
    for fl, c in sorted(calls.items(), key=lambda kv: -int(kv[1][h["diff_bp"]])):
        cl = collections.Counter(); first = None
        for i in sorted(paper[fl]):  # windows the paper scanned; a window without a mash row (dropped for N) fails in mash
            pp, pn, pc = paper[fl][i]; mo, mp, ma, md = mash[fl].get(i, (False, False, "NA", "NA"))
            if pp == mp: continue
            if mp: k = ("paper_no_alignment" if pn == 0 else "paper_own_only") + ("_tandem" if selfd[fl].get(i, 0) >= 3 else "")
            else: k = "mash_own_only" if mo else "mash_no_hit"
            cl[k] += 1; ow.write(f"{fl}\t{i}\t{k}\n"); first = first or (i, k, pc, ma, md, selfd[fl].get(i, 0))
        mc = cl.most_common(1)[0][0] if cl else "none"; main_n[mc] += 1; tot.update(cl); byarm[c[h["arm"]]][mc] += 1
        f = first or (None, ".", ".", ".", ".", ".")
        o.write("\t".join(map(str, [fl, c[h["arm"]], c[h["mash_start"]], c[h["mash_end"]], c[h["paper_start"]], c[h["paper_end"]], c[h["diff_bp"]], sum(cl.values()),
                ",".join(f"{k}:{v}" for k, v in cl.most_common()) or ".", mc, "." if f[0] is None else f[0] * 5, f[1], f[2], f[3], f[4], f[5]])) + "\n")
ow.close()
with open(OUT + ".classes.tsv", "w") as o:
    o.write("arm\t" + "\t".join(sorted(main_n)) + "\n")
    for a in sorted(byarm, key=lambda a: (len(a), a)): o.write(a + "\t" + "\t".join(str(byarm[a][k]) for k in sorted(main_n)) + "\n")
log("divergent windows by class: " + ", ".join(f"{k} {v}" for k, v in tot.most_common()))
log("flanks by main class: " + ", ".join(f"{k} {v}" for k, v in main_n.most_common()))
log(f"wrote {OUT}.flanks.tsv and {OUT}.classes.tsv")
