#!/usr/bin/env python3
"""Test whether mash misses a paper partner because of the fixed 5 kb window grid of the reference.
For sampled divergent windows (kmer_window_aln.py output, class mash_own_only, partner_in_ref > 0) take each reference partner flank,
read its alignment to the query window from the target PAF, and compute the mash distance (k 21, s 1000; canonical k-mers, strand-free) of
the query window to (a) the partner segment that the alignment places against the window (offset-matched, linear projection) and
(b) each reference grid window of the partner flank that overlaps that segment (as the mash run sees it). Mash and samtools in PATH.
usage: kmer_grid_test.py WINALN.tsv PAF_DIR FASTA.gz N_WINDOWS SEED OUT.tsv"""
import sys, gzip, random, subprocess, tempfile, os, re, datetime
WA, PD, FA, N, SEED, OUT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(FA + ".fai")}
rows = [l.rstrip("\n").split("\t") for l in open(WA)][1:]
rows = [r for r in rows if r[2] == "mash_own_only" and int(r[9]) > 0]
random.seed(SEED); rows = random.sample(rows, min(N, len(rows)))
log(f"{WA}: {len(rows)} sampled windows (seed {SEED})")
tmp = tempfile.mkdtemp(dir=os.path.dirname(os.path.abspath(OUT)))
def seq(region):
    return "".join(subprocess.run(["samtools", "faidx", FA, region], check=True, capture_output=True, text=True).stdout.split("\n")[1:])
def dist(a, b):
    fa, fb = f"{tmp}/a.fa", f"{tmp}/b.fa"; open(fa, "w").write(f">a\n{a}\n"); open(fb, "w").write(f">b\n{b}\n")
    r = subprocess.run(["mash", "dist", "-k", "21", "-s", "1000", fa, fb], check=True, capture_output=True, text=True).stdout.split("\t")
    return float(r[2]), r[4].strip()
def win(fl, i):  # flank coordinates [s, e) of telomere-first window i
    return (L[fl] - (i + 1) * 5000, L[fl] - i * 5000) if fl.endswith("_qarm") else (i * 5000, (i + 1) * 5000)
with open(OUT, "w") as o:
    o.write("flank\twindow\tpartner\tgi\toverlap\td_offset_matched\tshared_offset\td_best_grid\tshared_best_grid\tgrid_windows\n")
    for r in rows:
        fl, i = r[0], int(r[1]); s, e = win(fl, i); qs = seq(f"{fl}:{s + 1}-{e}")
        refs = set(r[10].split(","))
        paf = f"{PD}/hprcv2.1Mb.telo_500kb_trimmed.all-vs-{fl.translate(str.maketrans(':@#-', '____'))}.paf.gz"
        best = {}
        for l in gzip.open(paf, "rt"):
            c = l.split("\t")
            if c[0] not in refs: continue
            ts, te = int(c[7]), int(c[8]); ov = min(te, e) - max(ts, s)
            if ov < 3000: continue
            gi = next(float(x[5:]) for x in c[12:] if x.startswith("gi:f:"))
            if c[0] not in best or ov > best[c[0]][0]: best[c[0]] = (ov, gi, int(c[2]), int(c[3]), c[4], ts, te)
        for p, (ov, gi, ps, pe, strand, ts, te) in sorted(best.items()):
            a, b = max(ts, s), min(te, e)  # window part covered by the alignment, projected linearly onto the partner
            f0, f1 = (a - ts) / (te - ts), (b - ts) / (te - ts)
            x0, x1 = (ps + f0 * (pe - ps), ps + f1 * (pe - ps)) if strand == "+" else (pe - f1 * (pe - ps), pe - f0 * (pe - ps))
            # offset-matched partner segment: the same 5 kb span as the query window, centred on the projected part
            c0 = int(max(0, min(L[p] - 5000, (x0 + x1) / 2 - 2500))); d1, sh1 = dist(qs, seq(f"{p}:{c0 + 1}-{c0 + 5000}"))
            gw = [j for j in range(L[p] // 5000) if min(win(p, j)[1], x1) - max(win(p, j)[0], x0) > 0]
            gd = [(dist(qs, seq(f"{p}:{win(p, j)[0] + 1}-{win(p, j)[1]}")), j) for j in gw]
            (d2, sh2), _ = min(gd) if gd else ((1.0, "0/1000"), None)
            o.write(f"{fl}\t{i}\t{p}\t{gi}\t{ov}\t{d1}\t{sh1}\t{d2}\t{sh2}\t{','.join(map(str, gw))}\n")
for f in os.listdir(tmp): os.unlink(f"{tmp}/{f}")
os.rmdir(tmp); log(f"wrote {OUT}")
