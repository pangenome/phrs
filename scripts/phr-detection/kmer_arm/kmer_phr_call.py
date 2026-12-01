#!/usr/bin/env python3
"""Alignment-free PHR call from the mash reference stage (kmer_chunk.sbatch, chunk_*.ref.tsv), compared with the paper call.
usage: kmer_phr_call.py FAI PAPER_LEN_TSV OUT_PREFIX D STOP MINREF|paperN CHUNK.ref.tsv...
paperN (all-vs-all tables of kmerall_next.py): a window passes when >= 2 chromosomes (own counts) have >= N flanks; partners = other chromosomes with >= N.
Window i of a flank = 5 kb at i*5 kb from the telomere (q arms reverse-complemented by kmer_windows.py).
A window passes when a window of another chromosome, in MINREF or more reference flanks of other samples, is at mash distance <= D
(arms column of kmer_reduce.py; files without it: closest other arm only, MINREF must be 1). Windows dropped for N (no row) fail.
Scan from the telomere as find-multichr-regions-incremental.py does: failing windows stay pending, a pass adds them,
STOP consecutive failures end the scan. PHR = window 0 (the failing windows before the first pass are pending and join, as in the paper) to the last passing window. Windows past (L-5000)//5000+1 are ignored (partial).
Coordinates in the output are bp from the telomere ([start, end)); the paper call is converted (q arm: L - end, L - start).
Partners = chromosomes other than the own one: paper chrs_involved (chrN tokens), mash = chromosomes with >= MINREF reference flanks
in any window of the PHR (pending windows included, as in the paper).
Out: OUT.tsv (per flank), OUT.diff.tsv (flanks where the calls differ, sorted by |d start| + |d end|), OUT.arms.tsv (per arm),
OUT.regions.tsv (mash PHRs in flank coordinates: seq, start, end, for extract_phr_fasta.sbatch). Log to stderr."""
import sys, re, collections, datetime
FAI, PAPER, OUT, D, STOP = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5]); FILES = sys.argv[7:]
PAPERRULE = sys.argv[6].startswith("paper"); MINREF = int(sys.argv[6][5:] if PAPERRULE else sys.argv[6])
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
P = re.compile(r"^((([^#]+)#[^#]+)#[^:]+:\d+-\d+_(chr[0-9XY]+)_(p|q)arm)\|(\d+)\|\d+$")
log(f"FAI {FAI}, paper {PAPER}, out {OUT}, D {D}, stop {STOP}, min reference flanks {MINREF}, {len(FILES)} chunk files")
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FAI)}
pas = collections.defaultdict(dict); part = collections.defaultdict(dict); nrow = npass = 0; ncol = set()
for f in FILES:
    for l in open(f):
        if l.startswith("window\t"): continue
        c = l.rstrip("\n").split("\t"); m = P.match(c[0]); ncol.add(len(c))
        if not m: raise SystemExit(f"FATAL: bad window name {c[0]} in {f}")
        fl, ch, i = m.group(1), m.group(4), int(m.group(6)); nrow += 1
        if len(c) == 6 and PAPERRULE:
            cc = collections.Counter()
            for x in ([] if c[5] == "." else c[5].split(",")): a, n = x.rsplit(":", 1); cc[a[:-1]] += int(n)
            big = {k for k, v in cc.items() if v >= MINREF}; ok = len(big) >= 2
            pas[fl][i] = ok; part[fl][i] = big - {ch}; npass += ok; continue
        elif len(c) == 6:
            oth = set() if c[5] == "." else {a[:-1] for a, n in (x.rsplit(":", 1) for x in c[5].split(",")) if float(n) >= MINREF and a[:-1] != ch}
        elif MINREF == 1 and not PAPERRULE:  # old 5-column files: closest other arm only (same-chromosome best: pass only if n_arms shows a third arm)
            ok = c[3] != "NA" and float(c[3]) <= D and (c[2][:-1] != ch or int(c[4]) >= (3 if c[1] != "NA" else 2))
            oth = {c[2][:-1]} if ok and c[2][:-1] != ch else ({"other"} if ok else set())
        else: raise SystemExit(f"FATAL: {f} has no arms column, MINREF {MINREF} needs it")
        pas[fl][i] = bool(oth); part[fl][i] = oth; npass += bool(oth)
log(f"{nrow} window rows (columns {sorted(ncol)}), {len(pas)} flanks, {npass} windows pass")
chrok = re.compile(r"^chr[0-9XY]+$"); paper = {}
for l in open(PAPER):
    f = l.rstrip("\n").split("\t")
    if f[0] == "seq": continue
    own = P.match(f[0] + "|0|0").group(4)
    if f[3] == ".": paper[f[0]] = (None, None, set()); continue
    s, e = int(f[3]), int(f[4]); s, e = (s, e) if f[1] == "parm" else (L[f[0]] - e, L[f[0]] - s)
    paper[f[0]] = (s, e, {x for x in f[5].split(",") if chrok.match(x) and x != own})
log(f"paper call: {len(paper)} flanks, {sum(v[0] is not None for v in paper.values())} with PHR")
miss = [fl for fl in pas if fl not in L]
if miss: raise SystemExit(f"FATAL: {len(miss)} flanks not in FAI, e.g. {miss[:3]}")
arm_n = collections.Counter(); arm_m = collections.Counter(); arm_p = collections.Counter(); rows = []
fmt = lambda x: "." if x is None else x
for fl in sorted(pas):
    m = P.match(fl + "|0|0"); arm = m.group(4) + m.group(5); nw = (L[fl] - 5000) // 5000 + 1; p = pas[fl]
    first = last = None; fail = 0; seen = []
    for i in range(nw):
        seen.append(i)
        if p.get(i, False):
            if first is None: first = i
            last = i; fail = 0
        else:
            fail += 1
            if fail >= STOP: break
    ms, me = (None, None) if first is None else (0, (last + 1) * 5000)
    mp = set().union(*(part[fl].get(i, set()) for i in range(0, last + 1))) if first is not None else set()
    ps, pe, pp = paper.get(fl, (None, None, set())); inpaper = fl in paper
    ml = 0 if ms is None else me - ms; pl = 0 if ps is None else pe - ps
    dst = abs((ms or 0) - (ps or 0)) if (ms is None) == (ps is None) else max(ml, pl)
    den = abs((me or 0) - (pe or 0)) if (ms is None) == (ps is None) else 0
    jac = len(mp & pp) / len(mp | pp) if mp | pp else 1.0
    rows.append((fl, arm, L[fl], ms, me, ml, ps, pe, pl, dst + den, ",".join(sorted(mp)) or ".", ",".join(sorted(pp)) or ".",
                 ",".join(sorted(mp - pp)) or ".", ",".join(sorted(pp - mp)) or ".", round(jac, 3), inpaper))
    arm_n[arm] += 1; arm_m[arm] += ml > 0; arm_p[arm] += pl > 0
H = "flank\tarm\tflank_len\tmash_start\tmash_end\tmash_len\tpaper_start\tpaper_end\tpaper_len\tdiff_bp\tmash_partners\tpaper_partners\tmash_only_partners\tpaper_only_partners\tpartner_jaccard\tin_paper\n"
for name, sel in ((".tsv", rows), (".diff.tsv", sorted((r for r in rows if r[9] > 0 or r[14] < 1), key=lambda r: (-r[9], r[14])))):
    with open(OUT + name, "w") as o:
        o.write(H)
        for r in sel: o.write("\t".join(str(fmt(x)) for x in r) + "\n")
with open(OUT + ".regions.tsv", "w") as o:
    for r in rows:
        if r[3] is None: continue
        s, e = (r[3], r[4]) if r[1].endswith("p") else (r[2] - r[4], r[2] - r[3]); o.write(f"{r[0]}\t{s}\t{e}\n")
with open(OUT + ".arms.tsv", "w") as o:
    o.write("arm\tn_flanks\tmash_phr\tpaper_phr\n")
    for a in sorted(arm_n, key=lambda a: (len(a), a)): o.write(f"{a}\t{arm_n[a]}\t{arm_m[a]}\t{arm_p[a]}\n")
both = [r for r in rows if r[5] > 0 and r[8] > 0]
log(f"flanks {len(rows)} (not in the paper table: {sum(not r[15] for r in rows)}): both PHR {len(both)}, mash only {sum(r[5] > 0 and r[8] == 0 for r in rows)}, paper only {sum(r[5] == 0 and r[8] > 0 for r in rows)}, neither {sum(r[5] == 0 and r[8] == 0 for r in rows)}")
for t in (0, 5000, 10000, 50000, 100000):
    log(f"both PHR, |d start| + |d end| <= {t} bp: {sum(r[9] <= t for r in both)} of {len(both)}")
log(f"both PHR, identical partner chromosomes: {sum(r[14] == 1 for r in both)} of {len(both)}; partner Jaccard >= 0.8: {sum(r[14] >= 0.8 for r in both)}; median {sorted(r[14] for r in both)[len(both) // 2] if both else 'NA'}")
for k in (1, 5, 10):
    log(f"arms with >= {k} PHR flanks: mash {sum(v >= k for v in arm_m.values())}, paper {sum(v >= k for v in arm_p.values())} of {len(arm_n)}")
log(f"wrote {OUT}.tsv, {OUT}.diff.tsv, {OUT}.arms.tsv, {OUT}.regions.tsv")
