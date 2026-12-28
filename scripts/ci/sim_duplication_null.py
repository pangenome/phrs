#!/usr/bin/env python3
"""Simulated chromosome ends for the null "one duplication, then independent divergence" and a positive control.

PAIRS pairs of arms (chr1p/chr2p, chr3p/chr4p, ..., default 3), N haplotypes per arm, L bp per flank, telomere at position 0.
Each BLOCK bp has its own genealogy (stands for recombination between blocks). Time unit: 2Ne generations, so two
alleles of an arm differ by THETA on average and two copies on the two arms of a pair by THETA * (T + 1).
Scenarios:
  uniform      duplication T ago, the same mutation rate along the flank
  tipmu        duplication T ago, mutation rate multiplied near the telomere by the measured allelic profile
               (data/audit_sources/terra/allelic_alignability.tsv.xz, arm ALL, sat_class any, divergence of each 2 kb bin
               to 30 kb over the divergence at 48-50 kb, 1 beyond 30 kb)
  tipexchange  as uniform, but in the first TIP bp the two arms of a pair are one pool (complete exchange), positive control
Substitutions only. Output: FASTA to stdout, names <sample>#1#<contig>:0-<L-1>_<chrN>_parm (parsed by
telomere_end_ratio_curves.py). Log to stderr.
"""
import argparse, csv, lzma, sys, time
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--scenario", required=True, choices=["uniform", "tipmu", "tipexchange"])
ap.add_argument("--profile", help="allelic_alignability.tsv.xz (tipmu)")
ap.add_argument("--n", type=int, default=20); ap.add_argument("--length", type=int, default=300000)
ap.add_argument("--block", type=int, default=10000); ap.add_argument("--theta", type=float, default=0.0015)
ap.add_argument("--paralog", type=float, default=0.0089); ap.add_argument("--tip", type=int, default=20000)
ap.add_argument("--seed", type=int, default=1); ap.add_argument("--pairs", type=int, default=3)
ap.add_argument("--arms", type=int, default=2, help="arms per group (2 = pairs); more arms join in a coalescent that starts at the duplication")
a = ap.parse_args()
log = lambda s: print(f"[{time.strftime('%F %T %Z')}] {s}", file=sys.stderr, flush=True)
rng = np.random.default_rng(a.seed); T = a.paralog / a.theta - 1
mult = np.ones(a.length)
if a.scenario == "tipmu":
    rows = [r for r in csv.DictReader(lzma.open(a.profile, "rt"), delimiter="\t") if r["arm"] == "ALL" and r["sat_class"] == "any"]
    d = {int(r["bin_kb"].split("-")[0]): float(r["divergence_pct"]) for r in rows}
    for lo in range(0, 30, 2): mult[lo * 1000:(lo + 2) * 1000] = d[lo] / d[48]
    log("tipmu multipliers per 2 kb bin to 30 kb: " + " ".join(f"{d[lo] / d[48]:.2f}" for lo in range(0, 30, 2)))
log(f"scenario {a.scenario}, n {a.n} haplotypes per arm, {a.pairs} groups of {a.arms} arms, length {a.length}, block {a.block}, theta {a.theta}, paralog target {a.paralog}, T {T:.3f} (2Ne units), tip {a.tip}, seed {a.seed}")


def coalesce(k, t0):
    """Kingman coalescent of k lineages from time t0: returns [(time, child sets merged)], as (node leaves, birth, death)."""
    nodes = [(frozenset([i]), 0.0) for i in range(k)]; branches = []; t = t0
    while len(nodes) > 1:
        m = len(nodes); t += rng.exponential(2.0 / (m * (m - 1)))
        i, j = sorted(rng.choice(m, 2, replace=False))
        (li, bi), (lj, bj) = nodes[i], nodes[j]
        branches += [(li, t - bi), (lj, t - bj)]
        nodes = [x for q, x in enumerate(nodes) if q not in (i, j)] + [(li | lj, t)]
    return branches, nodes[0], t


comp = {65: 67, 67: 65, 71: 84, 84: 71}
nmut = 0
for pair in range(a.pairs):
    first = a.arms * pair + 1; ca, cb = first, first + 1
    anc = rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), a.length, p=[0.295, 0.205, 0.205, 0.295])
    seqs = np.tile(anc, (a.arms * a.n, 1))
    for s in range(0, a.length, a.block):
        e = min(s + a.block, a.length); w = mult[s:e]; rate = a.theta / 2 * w.sum()
        pooled = a.scenario == "tipexchange" and s < a.tip
        if pooled:
            br, _, _ = coalesce(a.arms * a.n, 0.0); branches = [(l, ln) for l, ln in br]
        else:
            branches = []
            tops = []
            for arm in range(a.arms):
                br, top, tmrca = coalesce(a.n, 0.0)
                branches += [(frozenset(x + arm * a.n for x in l), ln) for l, ln in br]
                tops.append((frozenset(x + arm * a.n for x in top[0]), tmrca))
            tj = max(max(t for _, t in tops), T)  # the ancestors of the arms join after the duplication
            while len(tops) > 1:
                m = len(tops); tj += rng.exponential(2.0 / (m * (m - 1))); i, j = sorted(rng.choice(m, 2, replace=False)) if m > 2 else (0, 1)
                branches += [(l, tj - t) for l, t in (tops[i], tops[j])]
                tops = [x for q, x in enumerate(tops) if q not in (i, j)] + [(tops[i][0] | tops[j][0], tj)]
        for leaves, ln in branches:
            k = rng.poisson(rate * ln)
            if not k: continue
            pos = s + rng.choice(e - s, k, p=w / w.sum()); idx = sorted(leaves); nmut += k
            for p in pos:
                b = seqs[idx[0], p]; nb = rng.choice([x for x in (65, 67, 71, 84) if x != b])
                seqs[idx, p] = nb
    for h in range(a.arms * a.n):
        arm = first + h // a.n
        name = f"SIM{arm:02d}{h % a.n:03d}#1#ctg{arm}_{h % a.n}:0-{a.length - 1}_chr{arm}_parm"
        sys.stdout.write(">" + name + "\n" + seqs[h].tobytes().decode() + "\n")
    da = np.mean([np.mean(seqs[i] != seqs[j]) for i in range(0, 4) for j in range(i + 1, 4)]); dp = np.mean([np.mean(seqs[i] != seqs[a.n + j]) for i in range(4) for j in range(4)])
    log(f"pair chr{ca}p/chr{cb}p: sampled allelic divergence {100 * da:.3f}%, paralogous {100 * dp:.3f}% (whole flank, 4 haplotypes per arm)")
log(f"mutations placed {nmut}")
