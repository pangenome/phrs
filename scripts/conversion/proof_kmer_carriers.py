#!/usr/bin/env python3
"""Which flanks carry a k-mer set, on both strands (R1 conversion proof, TUBB8).
Each --set NAME=FILE is a junction_kmers.py k-mer table (canonical k-mers in column 1). A flank carries a k-mer when the k-mer or its
reverse complement is a substring of the flank. Output: --out-flank one row per flank and set (n k-mers present of n in the set) and
--out-kmer one row per set, k-mer and arm (flanks of that arm carrying it, flanks of that arm scanned).
usage: proof_kmer_carriers.py --fasta FLANKS.fa (with .fai) --set A=a.tsv [--set B=b.tsv] [--arms chr10_p,chr18_p] --jobs 16 --out-flank F.tsv --out-kmer K.tsv"""
import argparse, collections, re, sys, time
from multiprocessing import Pool

log = lambda m: sys.stderr.write(f"[{time.strftime('%F %T')}] {m}\n")
RC = str.maketrans("ACGT", "TGCA")
SETS = {}


def work(job):
    path, recs = job
    out = []
    with open(path) as fh:
        for name, off, ln in recs:
            fh.seek(off); s = fh.read(ln).upper()
            out.append((name, {k: [i for i, (f, r) in enumerate(v) if f in s or r in s] for k, v in SETS.items()}))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True); ap.add_argument("--set", action="append", required=True)
    ap.add_argument("--arms", help="comma list of arms (chr10_p) to scan; default all"); ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--out-flank", required=True); ap.add_argument("--out-kmer", required=True)
    a = ap.parse_args()
    names = {}
    for s in a.set:
        n, f = s.split("=", 1)
        km = [l.split("\t")[0] for l in open(f).read().splitlines()[1:]]
        SETS[n] = [(k, k.translate(RC)[::-1]) for k in km]; names[n] = km
        log(f"set {n}: {len(km)} k-mers from {f}")
    arms = set(a.arms.split(",")) if a.arms else None
    arm_of = lambda n: re.search(r"_(chr[0-9XY]+_[pq])arm$", n).group(1)
    fai = [l.split("\t") for l in open(a.fasta + ".fai").read().splitlines()]
    recs = [(x[0], int(x[2]), int(x[1])) for x in fai if arms is None or arm_of(x[0]) in arms]
    log(f"fasta {a.fasta}: {len(fai)} flanks, scanning {len(recs)}, arms {sorted(arms) if arms else 'all'}, jobs {a.jobs}")
    chunks = [(a.fasta, recs[i:i + 20]) for i in range(0, len(recs), 20)]
    flank, kmer, nscan = [], collections.Counter(), collections.Counter()
    with Pool(a.jobs) as p:
        for done, res in enumerate(p.imap(work, chunks), 1):
            for name, hit in res:
                arm = arm_of(name); nscan[arm] += 1
                for k, idx in hit.items():
                    flank.append((name, arm, k, len(idx), len(SETS[k])))
                    for i in idx: kmer[(k, i, arm)] += 1
            if done % 100 == 0: log(f"{done} of {len(chunks)} chunks")
    with open(a.out_flank, "w") as fh:
        fh.write("flank\tarm\tset\tkmers_present\tkmers_in_set\n")
        for r in flank: fh.write("\t".join(map(str, r)) + "\n")
    with open(a.out_kmer, "w") as fh:
        fh.write("set\tkmer\tarm\tflanks_carrying\tflanks_scanned\n")
        for k, km in names.items():
            for i, x in enumerate(km):
                for arm in sorted(nscan): fh.write(f"{k}\t{x}\t{arm}\t{kmer[(k, i, arm)]}\t{nscan[arm]}\n")
    log(f"wrote {a.out_flank} ({len(flank)} rows) and {a.out_kmer}")


if __name__ == "__main__":
    main()
