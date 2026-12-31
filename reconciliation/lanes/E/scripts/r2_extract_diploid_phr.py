#!/usr/bin/env python3
"""Extract diploid PHR-PHR supporting read pairs from 001.allValidPairs for every
mouse Hi-C run (stage x replicate).

The HiC-Pro output files are sorted with LANG=en sort -k2,2V -k3,3n -k5,5V -k6,6n
(chrom1 version-sort, pos1 numeric).  For each of the 49 diploid PHR intervals
we locate the relevant chr1 block by lower_bound on the same ordering and read
only lines whose first mate is inside a PHR interval; a PHR-PHR pair has both
mates in PHRs and therefore appears in one of those scans.  All 49 intervals
are scanned (no whole-file pass).

Outputs per run:
  work/r2_phr_aggregate_<run>.tsv         counts by arm pair x mask subset
  work/r2_phr_target_reads_<run>.tsv.gz   full rows for selected target cells
  work/r2_phr_extra_sample_<run>.tsv.gz   reservoir sample of non-target reads
"""
import argparse, collections, csv, gzip, os, re, subprocess, sys, time
import random

ROOT = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T"
HIC = f"{ROOT}/HiC/hicpro"
INT = "tables/r2_diploid_phr_intervals.tsv"
TGT = "tables/r2_target_cells.tsv"
WORK = "work"
RES = 20000
RUNS = [f"{s}_rep{r}" for s in ("leptotene", "zygotene", "pachytene", "diplotene") for r in (1, 2)]
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
MAIN = {f"chr{i}_{h}" for i in range(1, 20) for h in ("PATERNAL", "MATERNAL")} | {"chrX_MATERNAL"}


def load_intervals():
    rows = list(csv.DictReader(open(INT), delimiter="\t"))
    by_chrom = collections.defaultdict(list)
    for r in rows:
        for k in ("phr_start0", "phr_end0", "bins_20k", "bins_sat50", "bins_keep50", "bin0", "bin1"):
            r[k] = int(r[k])
        by_chrom[r["chrom"]].append(r)
    for c in by_chrom:
        by_chrom[c].sort(key=lambda x: x["phr_start0"])
    return rows, by_chrom


def load_sat_frac():
    iv = collections.defaultdict(list)
    for l in open(f"{ROOT}/satmask/mask/sat.chrom.bed"):
        c, s, e = l.split()[:3]; iv[c].append((int(s), int(e)))
    sizes = {}
    for l in open(f"{HIC}/chrom.sizes"):
        c, n = l.split()[:2]; sizes[c] = int(n)
    out = {}
    for c, size in sizes.items():
        nb = (size + RES - 1) // RES
        cov = [0] * nb
        for s, e in iv.get(c, ()):
            b0 = s // RES; b1 = min(nb - 1, (e - 1) // RES)
            for b in range(b0, b1 + 1):
                bs, be = b * RES, min(size, (b + 1) * RES)
                cov[b] += max(0, min(e, be) - max(s, bs))
        frac = []
        for b in range(nb):
            bs, be = b * RES, min(size, (b + 1) * RES)
            frac.append(cov[b] / (be - bs) if be > bs else 0.0)
        out[c] = frac
    return out


def load_targets():
    t = {}
    for r in csv.DictReader(open(TGT), delimiter="\t"):
        if r["selected"] == "1":
            k = tuple(sorted((r["arm_a"], r["arm_b"])))
            t[k] = r["selection_reason"]
    return t


def chrom_ranks():
    names = [l.split()[0] for l in open(f"{HIC}/chrom.sizes")]
    p = subprocess.run("LANG=en sort -k1,1V", shell=True, input="\n".join(names) + "\n",
                       capture_output=True, text=True)
    order = p.stdout.splitlines()
    return {c: i for i, c in enumerate(order)}


class AvpIndex:
    def __init__(self, path, ranks):
        self.path = path
        self.size = os.path.getsize(path)
        self.ranks = ranks
        self.fh = open(path)

    def close(self):
        self.fh.close()

    def _key(self, line):
        x = line.split("\t")
        return (self.ranks[x[1]], int(x[2])), x

    def lower_bound(self, chrom, pos):
        fh = self.fh; size = self.size
        lo = 0; hi = size; target = (self.ranks[chrom], pos)
        it = 0
        while lo < hi:
            it += 1
            if it > 100:
                raise RuntimeError(f"lower_bound did not converge for {chrom}:{pos}")
            mid = (lo + hi) // 2
            fh.seek(mid)
            if mid > 0:
                fh.readline()
            line_start = fh.tell()
            line = fh.readline()
            if not line or line_start >= hi:
                fh.seek(lo)
                line = fh.readline()
                if not line:
                    return lo
                if self._key(line)[0] < target:
                    lo = fh.tell()
                else:
                    hi = lo
                continue
            if self._key(line)[0] < target:
                lo = fh.tell()
            else:
                hi = line_start
        return lo


def extract_run(run, intervals, by_chrom, sat_frac, targets, ranks, keep_sample=20000):
    avp = f"{HIC}/hicpro_output_{run}/hic_results/data/001/001.allValidPairs"
    if not os.path.exists(avp):
        raise SystemExit(f"missing {avp}")
    idx = AvpIndex(avp, ranks)
    stage, rep = run.split("_rep")
    agg = collections.defaultdict(collections.Counter)
    tgt_rows = []
    sample_rows = []
    rng = random.Random(12345)
    n_lines = n_phrpair = n_inter = n_same_chr = 0
    n_nontarget = 0
    n_target = 0; n_target_mask = 0
    target_set = set(targets)
    t0 = time.time()
    for chrom, ivs in by_chrom.items():
        for iv in ivs:
            off = idx.lower_bound(chrom, iv["phr_start0"] + 1)
            idx.fh.seek(off)
            while True:
                line = idx.fh.readline()
                if not line:
                    break
                x = line.rstrip("\n").split("\t")
                if len(x) < 12:
                    continue
                if x[1] != chrom:
                    break
                pos1 = int(x[2])
                if pos1 > iv["phr_end0"]:
                    break
                n_lines += 1
                c2 = x[4]
                if c2 not in by_chrom:
                    continue
                pos2 = int(x[5])
                iv2 = None
                for q in by_chrom[c2]:
                    if q["phr_start0"] < pos2 <= q["phr_end0"]:
                        iv2 = q
                        break
                if iv2 is None:
                    continue
                n_phrpair += 1
                if iv["base_chrom"] == iv2["base_chrom"]:
                    n_same_chr += 1
                    continue
                n_inter += 1
                arm1, arm2 = iv["arm"], iv2["arm"]
                ap = tuple(sorted((arm1, arm2)))
                kind = "".join(sorted((arm1[-1], arm2[-1])))
                st1, st2 = x[3], x[6]
                away1 = (st1 == "+") == arm1.endswith("p")
                away2 = (st2 == "+") == arm2.endswith("p")
                same_dir = away1 == away2
                same_strand = st1 == st2
                b1 = (pos1 - 1) // RES; b2 = (pos2 - 1) // RES
                f1 = sat_frac[chrom][b1] if b1 < len(sat_frac[chrom]) else 0.0
                f2 = sat_frac[c2][b2] if b2 < len(sat_frac[c2]) else 0.0
                sat1 = f1 >= 0.5; sat2 = f2 >= 0.5
                retained = (not sat1) and (not sat2)
                mq1 = int(x[10]) if x[10].isdigit() else -1
                mq2 = int(x[11]) if x[11].isdigit() else -1
                mqmin = min(mq1, mq2)
                for sub in (("all", True),
                            ("sat050_retained", retained),
                            ("sat050_masked", not retained)):
                    if not sub[1]:
                        continue
                    c = agg[(ap, sub[0])]
                    c["reads"] += 1
                    c["same_dir"] += same_dir
                    c["same_strand"] += same_strand
                    c["both_sat_bins"] += (sat1 and sat2)
                    c["one_sat_bin"] += (sat1 != sat2)
                    c["mq_le1"] += (mqmin <= 1)
                    c["mq_ge10"] += (mqmin >= 10)
                    c["mq_ge20"] += (mqmin >= 20)
                is_target = ap in target_set
                if is_target:
                    n_target += 1
                    n_target_mask += retained
                    tgt_rows.append((run, x[0], chrom, pos1, st1, iv["seq"], arm1,
                                     c2, pos2, st2, iv2["seq"], arm2, kind, f"{ap[0]}--{ap[1]}",
                                     targets[ap], int(same_dir), int(same_strand),
                                     b1, b2, int(sat1), int(sat2), int(retained),
                                     mq1, mq2, mqmin,
                                     round(f1, 4), round(f2, 4)))
                else:
                    n_nontarget += 1
                    # deterministic reservoir for non-target PHR pairs
                    if len(sample_rows) < keep_sample:
                        sample_rows.append((run, x[0], chrom, pos1, st1, arm1,
                                            c2, pos2, st2, arm2, kind, f"{ap[0]}--{ap[1]}",
                                            int(same_dir), int(same_strand), int(retained),
                                            mq1, mq2, mqmin))
                    else:
                        j = rng.randrange(n_nontarget)
                        if j < keep_sample:
                            sample_rows[j] = (run, x[0], chrom, pos1, st1, arm1,
                                              c2, pos2, st2, arm2, kind, f"{ap[0]}--{ap[1]}",
                                              int(same_dir), int(same_strand), int(retained),
                                              mq1, mq2, mqmin)
    idx.close()
    # write aggregate
    acols = ["run", "stage", "rep", "arm_a", "arm_b", "pair_kind", "subset", "reads",
             "same_dir", "same_strand", "both_sat_bins", "one_sat_bin",
             "mq_le1", "mq_ge10", "mq_ge20"]
    os.makedirs(WORK, exist_ok=True)
    with open(f"{WORK}/r2_phr_aggregate_{run}.tsv", "w") as o:
        o.write("\t".join(acols) + "\n")
        for (ap, sub), c in sorted(agg.items()):
            o.write("\t".join(str(v) for v in [run, stage, rep, ap[0], ap[1],
                                                 "".join(sorted((ap[0][-1], ap[1][-1]))), sub,
                                                 c["reads"], c["same_dir"], c["same_strand"],
                                                 c["both_sat_bins"], c["one_sat_bin"],
                                                 c["mq_le1"], c["mq_ge10"], c["mq_ge20"]]) + "\n")
    tcols = ["run", "read", "chrom1", "pos1", "strand1", "seq1", "arm1",
             "chrom2", "pos2", "strand2", "seq2", "arm2", "pair_kind", "arm_pair",
             "selection_reason", "same_dir_telomere", "same_strand",
             "bin1", "bin2", "sat1", "sat2", "sat050_retained",
             "mapq1", "mapq2", "mapq_min", "satfrac1", "satfrac2"]
    with gzip.open(f"{WORK}/r2_phr_target_reads_{run}.tsv.gz", "wt") as o:
        o.write("\t".join(tcols) + "\n")
        for r in tgt_rows:
            o.write("\t".join(str(v) for v in r) + "\n")
    scols = ["run", "read", "chrom1", "pos1", "strand1", "arm1",
             "chrom2", "pos2", "strand2", "arm2", "pair_kind", "arm_pair",
             "same_dir_telomere", "same_strand", "sat050_retained",
             "mapq1", "mapq2", "mapq_min"]
    with gzip.open(f"{WORK}/r2_phr_extra_sample_{run}.tsv.gz", "wt") as o:
        o.write("\t".join(scols) + "\n")
        for r in sample_rows:
            o.write("\t".join(str(v) for v in r) + "\n")
    print(f"{run}: lines={n_lines} phrpair={n_phrpair} inter={n_inter} same_chr={n_same_chr} "
          f"target={n_target} target_sat_ret={n_target_mask} elapsed={time.time()-t0:.1f}s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="*", default=RUNS)
    ap.add_argument("--sample", type=int, default=20000)
    a = ap.parse_args()
    _, by_chrom = load_intervals()
    sat_frac = load_sat_frac()
    targets = load_targets()
    ranks = chrom_ranks()
    for run in a.runs:
        extract_run(run, None, by_chrom, sat_frac, targets, ranks, keep_sample=a.sample)


if __name__ == "__main__":
    main()
