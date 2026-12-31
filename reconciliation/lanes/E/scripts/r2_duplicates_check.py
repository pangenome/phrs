#!/usr/bin/env python3
"""Duplicate audit for diploid 001.allValidPairs files (round 2).

allValidPairs is written by HiC-Pro after a coordinate sort + awk de-duplication
(merge_valid_interactions.log).  We record the library-wide allValidPairs line
count from that log and count duplicate read IDs, position pairs, and
position+strand tuples in random sampled chunks to verify the post-dedup state.
"""
import collections, csv, os, random, re

ROOT = "/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T"
HIC = f"{ROOT}/HiC/hicpro"
TAB = "tables"
RUNS = [f"{s}_rep{r}" for s in ("leptotene", "zygotene", "pachytene", "diplotene") for r in (1, 2)]


def main():
    rows = []
    for run in RUNS:
        avp = f"{HIC}/hicpro_output_{run}/hic_results/data/001/001.allValidPairs"
        size = os.path.getsize(avp)
        log = f"{HIC}/hicpro_output_{run}/logs/001/merge_valid_interactions.log"
        n_out = ""
        try:
            lines = open(log).read().splitlines()
            if lines:
                last = lines[-1].split()
                if len(last) >= 2 and last[-1].isdigit():
                    n_out = int(last[-1])
        except Exception:
            pass
        rng = random.Random(9876 + sum(map(ord, run)))
        ids = collections.Counter(); pos = collections.Counter(); pos_str = collections.Counter()
        n = 0
        with open(avp) as fh:
            for _ in range(10):
                off = rng.randrange(0, size - 2_000_000)
                fh.seek(off); fh.readline()
                for _ in range(10000):
                    l = fh.readline()
                    if not l: break
                    x = l.rstrip("\n").split("\t")
                    if len(x) < 7: continue
                    n += 1
                    ids[x[0]] += 1
                    k = (x[1], x[2], x[4], x[5]); pos[k] += 1
                    pos_str[k + (x[3], x[6])] += 1
        rows.append(dict(
            run=run, all_valid_pairs_written=int(n_out) if n_out != "" else "",
            sampled_rows=n,
            duplicate_read_ids=sum(v - 1 for v in ids.values() if v > 1),
            duplicate_position_pairs=sum(v - 1 for v in pos.values() if v > 1),
            duplicate_position_strand=sum(v - 1 for v in pos_str.values() if v > 1),
            note="allValidPairs is post-RM_DUP=1 (merge_valid_interactions.log awk dedup by coord)",
        ))
    cols = ["run", "all_valid_pairs_written", "sampled_rows", "duplicate_read_ids",
            "duplicate_position_pairs", "duplicate_position_strand", "note"]
    with open(f"{TAB}/r2_duplicates_check.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("rows", len(rows))


if __name__ == "__main__":
    main()
