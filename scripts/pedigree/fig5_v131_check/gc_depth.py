#!/usr/bin/env python3
"""Summary of gc_depth.sh: depth by GC class for Illumina cell and Element cell, each normalised by its own median depth in
windows with GC 40-50%, and the share of windows with depth < 20% of that median. Windows with any N are skipped.
usage: gc_depth.py HAP   (reads /scratch/guarracino/tmp/phrs/gc_depth/HAP.*.tsv, prints a table)
"""
import statistics, sys
H = sys.argv[1]; O = "/scratch/guarracino/tmp/phrs/gc_depth"
win = [l.split("\t") for l in open(f"{O}/{H}.windows.tsv")]
dep = {s: [int(l.rstrip("\n").split("\t")[3]) / 1000 for l in open(f"{O}/{H}.depth.{s}.tsv")] for s in ("illumina_cell", "element_cell")}
keep = [i for i, w in enumerate(win) if int(w[4]) == 0 and int(w[2]) - int(w[1]) == 1000]
print(f"{H}: {len(win)} windows, {len(keep)} kept (1 kb, no N)", file=sys.stderr)
BINS = [(0, .3), (.3, .35), (.35, .4), (.4, .45), (.45, .5), (.5, .55), (.55, .6), (.6, .65), (.65, .7), (.7, 1.01)]
gc = {i: float(win[i][3]) for i in keep}
ref = {s: statistics.median(dep[s][i] for i in keep if .4 <= gc[i] < .5) for s in dep}
print("GC_class\twindows\t" + "\t".join(f"{s}_median_depth\t{s}_relative\t{s}_pct_below_20pct" for s in dep))
for a, b in BINS:
    ii = [i for i in keep if a <= gc[i] < b]
    cols = []
    for s in dep:
        m = statistics.median(dep[s][i] for i in ii); low = sum(dep[s][i] < .2 * ref[s] for i in ii)
        cols += [f"{m:.1f}", f"{m / ref[s]:.2f}", f"{100 * low / len(ii):.2f}"]
    print(f"{a:.2f}-{min(b, 1):.2f}\t{len(ii)}\t" + "\t".join(cols))
print("reference median depth (GC 40-50%): " + ", ".join(f"{s} {ref[s]:.1f}" for s in ref), file=sys.stderr)
