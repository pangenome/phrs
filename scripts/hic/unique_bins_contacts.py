#!/usr/bin/env python3
"""R1-M4 restricted analysis: arm-level contact matrices from uniquely mappable bins only.

Mappability comes from the read-level simulation (sim_hic_null.py, realistic profile): every simulated pair carries its true
positions in its name (s<n>:<chr1>:<pos1>:<strand1>:<chr2>:<pos2>:<strand2>, first column of sim.allValidPairs), and
eval.reads.tsv (read = s<n>, side 1 or 2) gives where the pipeline placed each side and on which chromosome end (assigned_end, NA outside every end domain). The error that matters for contacts
between ends is a read placed on another chromosome end, so we compare ends with the haplotype removed (chr8_MATERNAL_p and
chr8_PATERNAL_p are the same end chr8_p). A read stays unless the pipeline places it on another end (a read placed outside
every end domain, assigned_end NA, creates no contact between ends). A placed read is foreign when it lands on an end that is
not its true end (true_end NA, a read from outside every end domain, counts as foreign). Per bin of size RES we count reads
that start there (origin) and how many stay, and reads placed there and how many are foreign. A bin is unique when origin >= MIN_ORIGIN, stay / origin >= 1 - MAX_OUT and
foreign / placed <= MAX_FOREIGN. Bins the simulation does not cover (origin < MIN_ORIGIN) are not unique.

For each contact map NAME=MCOOL:REGIONS_BED we rebuild the arm-level matrix exactly as analyze_hic_communities.py
(_extract_contacts: balanced matrix, inter-chromosomal region pairs, nansum per region pair, mean over region pairs, divided
by the summed region sizes of the two arms, zero diagonal, divided by the off-diagonal maximum) twice: all bins (regression
against the published matrix, --check NAME=TSV) and unique bins only (rows and columns of other bins set to 0, region
size = bp of unique bins inside the region). Writes OUT.bins.tsv (per-bin counts), OUT.NAME.all.tsv, OUT.NAME.unique.tsv
and OUT.NAME.regions.tsv (unique bp per region).
usage: unique_bins_contacts.py --reads EVAL_READS_TSV --pairs SIM_ALLVALIDPAIRS --res RES --map NAME=MCOOL:REGIONS_BED [...] [--check NAME=TSV ...]
       --out PREFIX [--min-origin 20] [--max-out 0.01] [--max-foreign 0.01]"""
import argparse, collections, re, sys, time
import numpy as np, cooler

ap = argparse.ArgumentParser()
ap.add_argument("--reads", required=True); ap.add_argument("--pairs", required=True); ap.add_argument("--res", type=int, required=True)
ap.add_argument("--map", nargs="+", required=True); ap.add_argument("--check", nargs="*", default=[])
ap.add_argument("--out", required=True); ap.add_argument("--min-origin", type=int, default=20)
ap.add_argument("--max-out", type=float, default=0.01); ap.add_argument("--max-foreign", type=float, default=0.01)
a = ap.parse_args()
log = lambda m: print(f"[{time.strftime('%F %T')}] {m}", file=sys.stderr, flush=True)
log(f"args {vars(a)}")

# 1. per-bin mappability from the simulation
truth = {}
with open(a.pairs) as f:
    for l in f:
        p = l.split("\t", 1)[0].split(":")
        truth[p[0]] = (p[1], int(p[2]), p[4], int(p[5]))
log(f"truth of {len(truth)} simulated pairs from {a.pairs}")
origin, stay, placed, foreign = (collections.Counter() for _ in range(4)); n = 0; miss = 0
with open(a.reads) as f:
    h = f.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
    for l in f:
        c = l.rstrip("\n").split("\t"); side = c[ix["side"]]
        if c[ix["read"]] not in truth:
            miss += 1; continue
        t = truth[c[ix["read"]]]
        tchr, tpos = (t[0], t[1]) if side == "1" else (t[2], t[3])
        tb = (tchr, (tpos - 1) // a.res); mb = (c[ix["assigned_chrom"]], (int(c[ix["assigned_pos"]]) - 1) // a.res)
        te, ae = (re.sub(r"_(MATERNAL|PATERNAL)", "", c[ix[k]]) for k in ("true_end", "assigned_end"))
        origin[tb] += 1; placed[mb] += 1; n += 1
        if ae in (".", "NA") or te == ae: stay[tb] += 1
        if ae not in (".", "NA") and te != ae: foreign[mb] += 1
uniq = {b for b in origin if origin[b] >= a.min_origin and stay[b] / origin[b] >= 1 - a.max_out
        and foreign[b] / placed[b] <= a.max_foreign}
log(f"simulated read sides {n} (without a pair in {a.pairs}: {miss}); bins with origin reads {len(origin)}, with >= {a.min_origin} {sum(v >= a.min_origin for v in origin.values())}, unique {len(uniq)}")
with open(f"{a.out}.bins.tsv", "w") as o:
    o.write("chrom\tbin_start\torigin\tstay\tplaced\tforeign\tunique\n")
    for b in sorted(set(origin) | set(placed)):
        o.write(f"{b[0]}\t{b[1] * a.res}\t{origin[b]}\t{stay[b]}\t{placed[b]}\t{foreign[b]}\t{int(b in uniq)}\n")

def arm_key(x):  # label order of analyze_hic_communities.py
    return (x.replace("chr", "").replace("X", "23").replace("Y", "24").split("_")[0].zfill(3), x.split("_")[1])

def matrices(mc, bed, name):
    clr = cooler.Cooler(f"{mc}::/resolutions/{a.res}"); chroms = set(clr.chromnames); mat = clr.matrix(balance=True)
    reg = collections.defaultdict(list)
    for l in open(bed):
        c = l.split("\t")[:4]; reg[c[3].strip()].append((c[0], int(c[1]), int(c[2])))
    labs = sorted(reg, key=arm_key); k = len(labs)
    def mask(chrom, s, e):  # 0/1 per bin row of mat.fetch(chrom:s-e) (bins overlapping [s, e))
        return np.array([(chrom, b) in uniq for b in range(s // a.res, (e - 1) // a.res + 1)], float)
    ubp = {}
    with open(f"{a.out}.{name}.regions.tsv", "w") as o:
        o.write("arm\tchrom\tstart\tend\tunique_bp\n")
        for lab in labs:
            tot = 0
            for chrom, s, e in reg[lab]:
                u = sum(max(0, min(e, (b + 1) * a.res) - max(s, b * a.res)) for b in range(s // a.res, (e - 1) // a.res + 1) if (chrom, b) in uniq)
                o.write(f"{lab}\t{chrom}\t{s}\t{e}\t{u}\n"); tot += u
            ubp[lab] = tot
    out = {}
    for mode in ("all", "unique"):
        M = np.zeros((k, k))
        for i in range(k):
            for j in range(i, k):
                tot = 0.0; npair = 0
                for ci, si, ei in reg[labs[i]]:
                    if ci not in chroms: continue
                    for cj, sj, ej in reg[labs[j]]:
                        if cj not in chroms or ci == cj: continue
                        sub = mat.fetch(f"{ci}:{si}-{ei}", f"{cj}:{sj}-{ej}")
                        if mode == "unique": sub = sub * mask(ci, si, ei)[:, None] * mask(cj, sj, ej)[None, :]
                        v = np.nansum(sub)
                        if np.isfinite(v): tot += v; npair += 1
                M[i, j] = M[j, i] = tot / npair if npair else tot
        size = {l: (sum(e - s for _, s, e in reg[l]) if mode == "all" else ubp[l]) for l in labs}
        for i in range(k):
            for j in range(k):
                if i != j:
                    ss = size[labs[i]] + size[labs[j]]
                    M[i, j] = M[i, j] / ss if ss > 0 else 0.0
        np.fill_diagonal(M, 0)
        if M.max() > 0: M /= M.max()
        with open(f"{a.out}.{name}.{mode}.tsv", "w") as o:
            o.write("\t" + "\t".join(labs) + "\n")
            for i, l in enumerate(labs): o.write(l + "\t" + "\t".join(repr(float(x)) for x in M[i]) + "\n")
        out[mode] = (labs, M)
        log(f"{name} {mode}: {k} arms, non-zero off-diagonal cells {int((M > 0).sum())}; arms with no unique bp {sum(ubp[l] == 0 for l in labs)}")
    return out

chk = dict(x.split("=", 1) for x in a.check)
for m in a.map:
    name, rest = m.split("=", 1); mc, bed = rest.rsplit(":", 1)
    log(f"{name}: mcool {mc}, regions {bed}")
    res = matrices(mc, bed, name)
    if name in chk:
        rows = [l.rstrip("\n").split("\t") for l in open(chk[name])]
        labs0 = rows[0][1:]; M0 = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
        labs, M = res["all"]
        if labs != labs0: sys.exit(f"FATAL {name}: label order differs from {chk[name]}")
        d = np.abs(M - M0).max()
        log(f"{name} regression vs {chk[name]}: max abs difference {d:.3e}")
        if d > 1e-9: sys.exit(f"FATAL {name}: all-bins matrix differs from the published one (max {d})")
log("done")
