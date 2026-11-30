#!/usr/bin/env python3
"""Does the sequence on the two sides of an ONT break belong to the same chromosome end? (a wrong join puts another end after the break)
usage: break_sides_map.py BREAKS_TSV OUTDIR [SIDE_BP=30000] [GAP_BP=1000]  BREAKS_TSV = breaks_within500kb.tsv (flank, start, len = distance from the telomere); needs samtools and minimap2 in PATH
For each flank: side A = SIDE_BP before the break (telomere side), side B = SIDE_BP after it (skipping GAP_BP), both telomere-first from the 5 Mb flank FASTA. All sides are mapped (minimap2 -x asm20 -c) to the first 700 kb
(telomere first) of the 48 CHM13 end flanks. Per side and CHM13 arm: aligned bp of hits with identity >= 0.9 and, on the own arm, the CHM13 start/end of the hits.
out OUTDIR/sides.tsv: flank, side, nonN_bp, own_bp, other_best_arm, other_best_bp, own_t_start, own_t_end"""
import sys, re, subprocess, collections, os, datetime
BR, OUT = sys.argv[1:3]; SIDE = int(sys.argv[3]) if len(sys.argv) > 3 else 30000; GAP = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
F = "/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/hprcv2.telo_5Mb_trimmed.all.fa.gz"; REFW = 700000
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(F + ".fai")}
NAME = re.compile(r"^([^#]+#[^#]+)#([^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$")
arm = lambda n: (lambda m: m.group(5)[3:] + m.group(6)[0])(NAME.match(n))
def get(nm, win):
    q = nm.endswith("_qarm"); n = L[nm]; reg = f"{nm}:{max(1, n - win + 1)}-{n}" if q else f"{nm}:1-{min(n, win)}"
    r = subprocess.run(["samtools", "faidx"] + (["-i"] if q else []) + [F, reg], capture_output=True, text=True)
    if r.returncode: sys.exit(f"FATAL samtools {reg}: {r.stderr[-300:]}")
    return "".join(r.stdout.split("\n", 1)[1].split()).upper()
os.makedirs(OUT, exist_ok=True)
with open(f"{OUT}/ref.fa", "w") as o:
    for n in L:
        if n.startswith("CHM13#0#"): o.write(f">{arm(n)}\n{get(n, REFW)}\n")
rows = [l.rstrip("\n").split("\t") for l in open(BR)]; h = rows[0]; rows = [dict(zip(h, r)) for r in rows[1:]]; seqs = {}
with open(f"{OUT}/sides.fa", "w") as o:
    for i, r in enumerate(rows):
        s, ln = int(r["start"]), int(r["len"]); full = get(r["flank"], s + ln + GAP + SIDE + 10)
        for side, a, b in (("A", max(0, s - SIDE), s), ("B", s + ln + GAP, s + ln + GAP + SIDE)):
            sq = full[a:b]; seqs[(i, side)] = sq; o.write(f">{i}|{side}\n{sq}\n")
log(f"{len(rows)} breaks, {len(seqs)} sides")
p = subprocess.run(["minimap2", "-x", "asm20", "-c", "-N", "50", "-p", "0.3", "-t", "8", f"{OUT}/ref.fa", f"{OUT}/sides.fa"], capture_output=True, text=True)
if p.returncode: sys.exit(f"FATAL minimap2: {p.stderr[-300:]}")
H = collections.defaultdict(list)
for l in p.stdout.splitlines():
    f = l.split("\t"); idn = int(f[9]) / int(f[10])
    if idn >= 0.9: H[f[0]].append((f[5], int(f[10]), int(f[7]), int(f[8])))
with open(f"{OUT}/sides.tsv", "w") as o:
    o.write("flank\tside\tnonN_bp\town_bp\tother_best_arm\tother_best_bp\town_t_start\town_t_end\n")
    for i, r in enumerate(rows):
        own = arm(r["flank"])
        for side in "AB":
            sq = seqs[(i, side)]; hs = H.get(f"{i}|{side}", []); ownh = [x for x in hs if x[0] == own]; oth = collections.Counter()
            for a, n, ts, te in hs:
                if a != own: oth[a] += n
            ob = oth.most_common(1)[0] if oth else ("", 0)
            o.write(f"{r['flank']}\t{side}\t{sum(c != 'N' for c in sq)}\t{sum(x[1] for x in ownh)}\t{ob[0]}\t{ob[1]}\t{min([x[2] for x in ownh] or [-1])}\t{max([x[3] for x in ownh] or [-1])}\n")
log("done")
