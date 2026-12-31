#!/usr/bin/env python3
"""Build a genome-wide GATC-start-position index for the 39 main diploid mouse
chromosomes (B6 chr1-19 = *_PATERNAL, CAST chr1-19 = *_MATERNAL, CAST chrX =
chrX_MATERNAL) from B6.PanSN.fa and CAST.PanSN.fa.

The .fai byte offsets let us read each chromosome block directly, strip newlines,
uppercase (the assembly is soft-masked), and record every GATC start coordinate
as a 0-based chromosome offset.  Saves work/r2_gatc_index.npz.
"""
import collections, os, time
import numpy as np

DATA = "/moosefs/guarracino/HPRCv2/data/mouse_T2T"
WORK = "work"


def load_fai(path):
    out = {}
    for l in open(path):
        c, n, off, lb, lw = l.rstrip("\n").split("\t")
        out[c] = (int(n), int(off), int(lb), int(lw))
    return out


def chrom_positions(fa, rec, name):
    n, off, lb, lw = rec
    nb = (n + lb - 1) // lb
    with open(fa, "rb") as fh:
        fh.seek(off)
        raw = fh.read(nb * lw)
    seq = raw.replace(b"\n", b"").replace(b"\r", b"")
    if len(seq) < n:
        raise SystemExit(f"short read {name}: {len(seq)} < {n}")
    seq = seq[:n].upper()
    pos = []
    i = 0
    while True:
        j = seq.find(b"GATC", i)
        if j < 0:
            break
        pos.append(j)
        i = j + 1
    return np.asarray(pos, dtype=np.int32)


def main():
    t0 = time.time()
    os.makedirs(WORK, exist_ok=True)
    b6 = load_fai(f"{DATA}/B6.PanSN.fa.fai")
    ca = load_fai(f"{DATA}/CAST.PanSN.fa.fai")
    out = {}
    for i in range(1, 20):
        pname = f"chr{i}_PATERNAL"
        fname = f"B6#1#chr{i}"
        out[pname] = chrom_positions(f"{DATA}/B6.PanSN.fa", b6[fname], fname)
        mname = f"chr{i}_MATERNAL"
        fname = f"CAST#2#chr{i}"
        out[mname] = chrom_positions(f"{DATA}/CAST.PanSN.fa", ca[fname], fname)
    out["chrX_MATERNAL"] = chrom_positions(f"{DATA}/CAST.PanSN.fa", ca["CAST#2#chrX"], "CAST#2#chrX")
    np.savez_compressed(f"{WORK}/r2_gatc_index.npz", **out)
    print("chroms", len(out), "total sites", sum(len(v) for v in out.values()),
          "elapsed", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
