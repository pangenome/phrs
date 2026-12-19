#!/usr/bin/env python3
"""Read named sequences of a bgzip FASTA (with .fai and .gzi) and write them as FASTA on stdout, with Python 3.7 and no samtools.
usage on the host that holds the file (read only):
  ssh octopus01 'python3 - /moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz NAME1,NAME2' < make_homogenization_fetch_windows.py > STAGE/hg03239_windows.fa"""
import struct, sys, zlib
fa, names = sys.argv[1], sys.argv[2].split(",")
fai = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:] for l in open(fa + ".fai")}
g = open(fa + ".gzi", "rb").read(); n = struct.unpack("<Q", g[:8])[0]
blocks = [(0, 0)] + [struct.unpack("<QQ", g[8 + 16 * i:24 + 16 * i]) for i in range(n)]  # (compressed offset, uncompressed offset) of every bgzip block
f = open(fa, "rb")
for name in names:
    ln, off, lb, lw = map(int, fai[name]); need = ln + (ln + lb - 1) // lb * (lw - lb)
    co, uo = [b for b in blocks if b[1] <= off][-1]; f.seek(co); buf = b""; skip = off - uo
    while len(buf) < skip + need:
        hdr = f.read(18); bsize = struct.unpack("<H", hdr[16:18])[0] + 1; buf += zlib.decompress(hdr + f.read(bsize - 18), 31)
    seq = buf[skip:skip + need].replace(b"\n", b"")[:ln]; assert len(seq) == ln, (name, len(seq), ln)
    sys.stdout.write(">" + name + "\n" + seq.decode() + "\n")
