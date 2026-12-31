#!/usr/bin/env python3
"""Sample matched ordinary high-confidence trans and short-cis read pairs from the
same diploid 001.allValidPairs files for round-2 comparison.

For every run, random contiguous chunks of the coordinate-sorted allValidPairs
file are read (seek + readline; no full-file scan, no binary search).  Pairs on
the 39 main diploid chromosomes whose mates lie outside all PHR windows are
classified as trans, short_cis_20k (1-20 kb), or cis_20_50k (20-50 kb).  We keep
summary counts by MAPQ stratum and orientation, plus reservoir samples (equal per
MAPQ stratum) with read positions for reference cut-distance computation.

Writes:
  work/r2_controls_summary_<run>.tsv
  work/r2_controls_sample_<run>.tsv.gz
"""
import argparse, collections, csv, gzip, os, random, time

ROOT = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T"
HIC = f"{ROOT}/HiC/hicpro"
INT = "tables/r2_diploid_phr_intervals.tsv"
WORK = "work"
RUNS = [f"{s}_rep{r}" for s in ("leptotene", "zygotene", "pachytene", "diplotene") for r in (1, 2)]
MAIN = {f"chr{i}_{h}" for i in range(1, 20) for h in ("PATERNAL", "MATERNAL")} | {"chrX_MATERNAL"}


def load_phr_intervals():
    by_chrom = collections.defaultdict(list)
    for r in csv.DictReader(open(INT), delimiter="\t"):
        by_chrom[r["chrom"]].append((int(r["phr_start0"]), int(r["phr_end0"])))
    return by_chrom


def in_phr(by_chrom, chrom, pos):
    for s, e in by_chrom.get(chrom, ()):
        if s < pos <= e:
            return True
    return False


def mq_stratum(mq):
    if mq <= 1: return "le1"
    if mq < 10: return "2_9"
    if mq < 20: return "10_19"
    return "ge20"


def extract_run(run, by_chrom, n_chunks=30, chunk_lines=20000, per_stratum=2000, seed0=20261231):
    avp = f"{HIC}/hicpro_output_{run}/hic_results/data/001/001.allValidPairs"
    size = os.path.getsize(avp)
    rng = random.Random(seed0 + sum(map(ord, run)))
    groups = ("trans", "short_cis_20k", "cis_20_50k")
    counters = collections.defaultdict(collections.Counter)  # (group, stratum) -> Counter
    reservoirs = collections.defaultdict(list)  # (group, stratum) -> list rows
    seen = collections.Counter()  # (group, stratum) -> total
    n_read = 0
    t0 = time.time()
    with open(avp) as fh:
        for _ in range(n_chunks):
            off = rng.randrange(0, size - 2_000_000)
            fh.seek(off)
            fh.readline()
            for _ in range(chunk_lines):
                line = fh.readline()
                if not line:
                    break
                x = line.rstrip("\n").split("\t")
                if len(x) < 12:
                    continue
                n_read += 1
                c1, c2 = x[1], x[4]
                if c1 not in MAIN or c2 not in MAIN:
                    continue
                try:
                    p1, p2 = int(x[2]), int(x[5])
                    m1, m2 = int(x[10]), int(x[11])
                except ValueError:
                    continue
                if in_phr(by_chrom, c1, p1) or in_phr(by_chrom, c2, p2):
                    continue
                if c1 != c2:
                    group = "trans"; dist = -1
                    # orientation from the two strands only (no left/right across chromosomes)
                    orient = x[3] + x[6]
                else:
                    dist = abs(p2 - p1)
                    if dist < 1:
                        continue
                    if dist <= 20000:
                        group = "short_cis_20k"
                    elif dist <= 50000:
                        group = "cis_20_50k"
                    else:
                        continue
                    # orient relative to the left mate: +-/ -+ / ++ / --
                    if p1 < p2:
                        l, r = x[3], x[6]
                    elif p2 < p1:
                        l, r = x[6], x[3]
                    else:
                        continue
                    if l == "+" and r == "-":
                        orient = "inward"
                    elif l == "-" and r == "+":
                        orient = "outward"
                    elif l == "+" and r == "+":
                        orient = "ff"
                    else:
                        orient = "rr"
                same_strand = x[3] == x[6]
                mqmin = min(m1, m2)
                st = mq_stratum(mqmin)
                c = counters[(group, st)]
                c["reads"] += 1
                c["same_strand"] += same_strand
                c["orient_" + orient] += 1
                seen[(group, st)] += 1
                row = (run, group, x[0], c1, p1, x[3], c2, p2, x[6], dist, orient,
                       int(same_strand), m1, m2, mqmin, st)
                res = reservoirs[(group, st)]
                if len(res) < per_stratum:
                    res.append(row)
                else:
                    j = rng.randrange(seen[(group, st)])
                    if j < per_stratum:
                        res[j] = row
    # write
    os.makedirs(WORK, exist_ok=True)
    scols = ["run", "group", "mq_stratum", "reads", "same_strand", "same_strand_pct",
             "orient_inward", "orient_outward", "orient_ff", "orient_rr",
             "orient_plusplus", "orient_plusminus", "orient_minusplus", "orient_minusminus"]
    with open(f"{WORK}/r2_controls_summary_{run}.tsv", "w") as o:
        o.write("\t".join(scols) + "\n")
        for (g, st), c in sorted(counters.items()):
            n = c["reads"]
            o.write("\t".join(str(v) for v in [
                run, g, st, n, c["same_strand"], round(100 * c["same_strand"] / n, 2) if n else "",
                c["orient_inward"], c["orient_outward"], c["orient_ff"], c["orient_rr"],
                c["orient_++"], c["orient_+-"], c["orient_-+"], c["orient_--"],
            ]) + "\n")
    dcols = ["run", "group", "read", "chrom1", "pos1", "strand1", "chrom2", "pos2", "strand2",
             "dist", "orient", "same_strand", "mapq1", "mapq2", "mapq_min", "mq_stratum"]
    with gzip.open(f"{WORK}/r2_controls_sample_{run}.tsv.gz", "wt") as o:
        o.write("\t".join(dcols) + "\n")
        for key in sorted(reservoirs):
            for r in reservoirs[key]:
                o.write("\t".join(str(v) for v in r) + "\n")
    tot = sum(seen.values())
    print(f"{run}: sampled lines={n_read} kept={tot} elapsed={time.time()-t0:.1f}s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="*", default=RUNS)
    ap.add_argument("--chunks", type=int, default=30)
    ap.add_argument("--chunk-lines", type=int, default=20000)
    ap.add_argument("--per-stratum", type=int, default=2000)
    a = ap.parse_args()
    by_chrom = load_phr_intervals()
    for run in a.runs:
        extract_run(run, by_chrom, a.chunks, a.chunk_lines, a.per_stratum)


if __name__ == "__main__":
    main()
