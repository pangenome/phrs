#!/bin/bash
#SBATCH -J maincomp -c 4 --mem=64G -t 6:00:00 --exclude=octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/odgistats/maincomp.%j.log
# Paths in the largest connected component of the final PHR graph (paper.tex Results: "Its main connected component contains N of the
# sequences"). odgi view -g streams the GFA, union-find over L lines gives node components, each P line is assigned to its first node's
# component (L lines can precede S lines, so f() adds unseen nodes; a path is connected, so all its nodes share one component). First version (odgi explode -b 1 -p, job 2994574) wrote no file.
set -euxo pipefail
O=/moosefs/guarracino/pggb_wfmash023/smoothxg/deps/odgi/bin/odgi; G=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/pggb/hprcv2.1Mb.telo_trimmed.p95.id95.final33.fa.gz.6e0e250.11fba48.645f51d.smooth.final.og
echo "[$(date -Is)] host $(hostname); graph $G"
$O view -i $G -g -t 4 | python3 -c '
import sys, collections
par = {}
def f(x):
    par.setdefault(x, x)
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x
paths = []; nS = nL = 0
for l in sys.stdin:
    t = l[0]
    if t == "S":
        par.setdefault(l.split("\t", 2)[1], l.split("\t", 2)[1]); nS += 1
    elif t == "L":
        a, b = l.split("\t")[1], l.split("\t")[3]; ra, rb = f(a), f(b); nL += 1
        if ra != rb: par[ra] = rb
    elif t == "P":
        x = l.split("\t", 3); paths.append((x[1], x[2].split(",", 1)[0][:-1]))
comp = collections.Counter(f(n) for n in par)
pc = collections.Counter(f(s) for _, s in paths)
big = comp.most_common(1)[0][0]
print("nodes", nS, "links", nL, "components", len(comp), "paths", len(paths))
print("paths in main component (most nodes):", pc[big], "of", len(paths), "= %.2f%%" % (100 * pc[big] / len(paths)))
print("paths per component (top 12):", pc.most_common(12))
print("paths outside the main component:"); [print(" ", p) for p, s in paths if f(s) != big]
'
echo "[$(date -Is)] done"
