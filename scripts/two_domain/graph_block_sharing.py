#!/usr/bin/env python3
"""Per-node and per-block sharing breadth from a pangenome graph of PHR flanks.

Purpose
-------
Test the second half of the Flint et al. (1997) / Mefford & Trask (2002)
two-domain model, which the existing per-window test (report 04, "Two-domain
subtelomeric model test") does not address:

  distal domain  = SHORT blocks, repeated at MANY chromosome ends
  proximal domain = LONGER blocks, shared with FEW chromosome ends

The unit of the test must be a real segment of the graph, not a merged
union interval. In ``data/all-vs-all.1Mb.p95.id95.len.tsv`` one row is the
merged telomere-anchored PHR extent of one flank, and its ``arms_involved``
is a union over that whole extent. A longer union therefore collects more
arms by construction (per-arm rho(length, breadth) = +0.48), so that table
cannot separate the two polarities. This script works on graph SEGMENTS and
on runs of consecutive segments that share the same arm set ("blocks").

Definitions
-----------
node   : one GFA segment. ``n_arms`` = number of distinct chromosome arms
         whose path traverses the node.
block  : a maximal run of consecutive nodes along one path whose arm set is
         identical. NOTE ``n_arms`` of a block is the arm set of the nodes it
         contains, i.e. still an intersection-free quantity per position, so a
         block does NOT grow its breadth just by being longer.

Orientation
-----------
The PHR FASTA is cut so that the telomere is at the path START for ``_parm``
flanks and at the path END for ``_qarm`` flanks (see ``code.md``, "pggb graph
rebuilt without the 28 flanks"; the same convention as region_start/region_end
in ``data/all-vs-all.1Mb.p95.id95.len.tsv``, where every block is anchored at
offset 0 on p arms and at 500000 on q arms). ``dist_kb`` below is therefore
measured from the telomere: ``offset`` for p arms, ``path_len - offset`` for
q arms.

Usage
-----
    python3 scripts/two_domain/graph_block_sharing.py \
        --gfa /moosefs/guarracino/HPRCv2/PHR_III/pggb_clean28/pggb/*.smooth.final.gfa.gz \
        --out-prefix /moosefs/guarracino/HPRCv2/PHR_III/plots/two_domain_block

Accepts a plain/gzipped GFA, or an ``.og`` odgi graph (converted on the fly
with ``odgi view -g``). Needs only the Python standard library.
"""

from __future__ import annotations

import argparse
import gzip
import io
import re
import subprocess
import sys
from collections import defaultdict

ARM_RE = re.compile(r"(chr[0-9A-Za-z]+)((?:_(?:parm|qarm|p|q)))$")


def die(msg):
    sys.stderr.write("ERROR: %s\n" % msg)
    sys.exit(1)


def open_text(path):
    """Open a plain or gzipped text file, or pipe an odgi graph through odgi view."""
    if path.endswith(".og") or path.endswith(".og.gz"):
        odgi = subprocess.Popen(
            ["odgi", "view", "-i", path, "-g"], stdout=subprocess.PIPE, text=True
        )
        return io.TextIOWrapper(odgi.stdout.buffer, encoding="utf-8")
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_arm(path_name):
    """Return (arm, side) from a PHR path name, or (None, None).

    CHM13#0#chr1:2706-297706_chr1_parm        -> ('chr1_p', 'p')
    NA18570_1_CM087669.1_12028_5012027_chr18_parm -> ('chr18_p', 'p')
    """
    m = ARM_RE.search(path_name)
    if not m:
        return None, None
    side = "p" if m.group(2) in ("_parm", "_p") else "q"
    return "%s_%s" % (m.group(1), side), side


def add_arm_bits(arm_names, order):
    if arm_names not in order:
        order[arm_names] = len(order)
    return 1 << order[arm_names]


def popcount(x):
    return bin(x).count("1")


def parse_walk(fields):
    """GFA1.1 W line -> (name, list of node names). W sample hap seq start end walk"""
    if len(fields) < 7:
        return None, None
    name = "#".join(fields[1:5])
    walk = fields[6]
    nodes = [re.split(r"[<>]", tok)[-1] for tok in re.split(r"(?=[<>])", walk) if tok.strip("<>")]
    return name, nodes


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gfa", required=True, help="GFA (plain/.gz) or odgi .og graph")
    ap.add_argument("--out-prefix", required=True, help="prefix for nodes.tsv and blocks.tsv")
    ap.add_argument("--bridge", type=int, default=0,
                    help="merge two same-arm-set runs separated by <= BRIDGE bp (default 0 = off)")
    ap.add_argument("--min-block-len", type=int, default=0, help="drop blocks shorter than this (bp)")
    ap.add_argument("--max-blocks", type=int, default=0, help="write at most N blocks (0 = all, for smoke tests)")
    ap.add_argument("--max-paths", type=int, default=0, help="use at most N paths (0 = all, for pilot runs)")
    ap.add_argument("--no-blocks", action="store_true", help="skip the block table (nodes only)")
    ap.add_argument("--node-arms", default="",
                    help="comma-separated arms (e.g. chr3_q,chr15_q,chr19_p) for which a per-node "
                         "coverage table is written; used by the f7501 test")
    args = ap.parse_args()

    # ---- pass 1: segment lengths -------------------------------------------------
    nlen = {}
    with open_text(args.gfa) as fh:
        for line in fh:
            if line.startswith("S\t"):
                f = line.rstrip("\n").split("\t")
                seq = f[2] if len(f) > 2 else ""
                if seq == "*":
                    ln = None
                    for tag in f[3:]:
                        if tag.startswith("LN:i:"):
                            ln = int(tag[5:])
                    if ln is None:
                        die("segment %s has no sequence and no LN:i tag" % f[1])
                    nlen[f[1]] = ln
                else:
                    nlen[f[1]] = len(seq)
    if not nlen:
        die("no S lines found in %s" % args.gfa)
    sys.stderr.write("segments: %d\n" % len(nlen))

    # ---- pass 2: node breadth + per-path length and arm union --------------------
    order = {}
    npaths = defaultdict(int)
    narmmask = defaultdict(int)      # node -> bitmask of arms
    sumdist = defaultdict(float)     # node -> sum of dist_kb, one term per path
    mindist = {}
    maxdist = {}
    path_len = {}
    path_arm = {}
    path_union = {}

    def walk_paths():
        seen = 0
        with open_text(args.gfa) as fh:
            for line in fh:
                if args.max_paths and seen >= args.max_paths:
                    return
                if line.startswith("P\t"):
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 3:
                        continue
                    name = f[1]
                    nodes = [tok[:-1] if tok[-1] in "+-" else tok for tok in f[2].split(",")]
                elif line.startswith("W\t"):
                    name, nodes = parse_walk(line.rstrip("\n").split("\t"))
                    if name is None:
                        continue
                else:
                    continue
                seen += 1
                yield name, [n for n in nodes if n]

    for name, nodes in walk_paths():
        arm, side = parse_arm(name)
        if arm is None:
            continue
        bit = add_arm_bits(arm, order)
        total = 0
        for n in nodes:
            ln = nlen.get(n)
            if ln is None:
                die("path %s references unknown segment %s" % (name, n))
            total += ln
        path_len[name] = total
        path_arm[name] = (arm, side)
        for n in nodes:
            npaths[n] += 1
            narmmask[n] |= bit

    # a second walk fills in distances and the per-flank arm union (narmmask is
    # only complete after the walk above, so the union cannot be built there)
    wanted_arms = {a for a in args.node_arms.split(",") if a}
    na_count = defaultdict(lambda: defaultdict(int))   # arm -> node -> n_paths
    na_sum = defaultdict(lambda: defaultdict(float))   # arm -> node -> sum dist_kb
    for name, nodes in walk_paths():
        if name not in path_len:
            continue
        arm, side = path_arm[name]
        total = path_len[name]
        keep_arm = arm in wanted_arms
        off = 0
        union = 0
        for n in nodes:
            ln = nlen[n]
            mid = off + ln / 2.0
            d = mid if side == "p" else total - mid
            sumdist[n] += d
            union |= narmmask[n]
            if keep_arm:
                na_count[arm][n] += 1
                na_sum[arm][n] += d
            if n not in mindist or d < mindist[n]:
                mindist[n] = d
            if n not in maxdist or d > maxdist[n]:
                maxdist[n] = d
            off += ln
        path_union[name] = union

    arm_by_index = [None] * len(order)
    for arm_name, idx in order.items():
        arm_by_index[idx] = arm_name

    def arms_of(mask):
        names = [a for i, a in enumerate(arm_by_index) if mask >> i & 1]
        return ",".join(sorted(names))

    def n_chroms_of(mask):
        return len({a.rsplit("_", 1)[0] for a in arms_of(mask).split(",") if a})

    nodes_path = args.out_prefix + ".nodes.tsv"
    n_written = 0
    with open(nodes_path, "w") as out:
        out.write("node\tnode_len\tn_paths\tn_arms\tn_chroms\tmean_dist_kb\tmin_dist_kb\tmax_dist_kb\tarms\n")
        for n, ln in nlen.items():
            c = npaths.get(n, 0)
            if c == 0:
                continue
            mask = narmmask[n]
            out.write("%s\t%d\t%d\t%d\t%d\t%.2f\t%.2f\t%.2f\t%s\n" % (
                n, ln, c, popcount(mask), n_chroms_of(mask),
                sumdist[n] / c / 1000.0, mindist[n] / 1000.0, maxdist[n] / 1000.0, arms_of(mask)))
            n_written += 1
    sys.stderr.write("nodes written: %d -> %s\n" % (n_written, nodes_path))

    if wanted_arms:
        na_path = args.out_prefix + ".nodearms.tsv"
        with open(na_path, "w") as out:
            out.write("node\tnode_len\tarm\tn_paths\tmean_dist_kb\tnode_n_arms\t"
                      "node_mean_dist_kb\n")
            for arm in sorted(na_count):
                for n, c in na_count[arm].items():
                    out.write("%s\t%d\t%s\t%d\t%.2f\t%d\t%.2f\n" % (
                        n, nlen[n], arm, c, na_sum[arm][n] / c / 1000.0,
                        popcount(narmmask[n]), sumdist[n] / npaths[n] / 1000.0))
        sys.stderr.write("node x arm rows written -> %s\n" % na_path)

    if args.no_blocks:
        return

    # ---- pass 3: blocks (runs of consecutive nodes with an identical arm set) ----
    blocks_path = args.out_prefix + ".blocks.tsv"
    written = 0
    with open(blocks_path, "w") as out:
        out.write("path\tarm\tside\tblock_start_kb\tblock_end_kb\tblock_len_kb\t"
                  "dist_kb\tn_arms\tn_chroms\tflank_n_arms\tflank_len_kb\tarms\n")
        for name, nodes in walk_paths():
            if name not in path_len:
                continue
            arm, side = path_arm[name]
            total = path_len[name]
            flank_narms = popcount(path_union[name])
            runs = []
            off = 0
            for n in nodes:
                ln = nlen[n]
                mask = narmmask[n]
                if runs and runs[-1][2] == mask:
                    runs[-1][1] = off + ln
                else:
                    runs.append([off, off + ln, mask])
                off += ln
            if args.bridge > 0 and len(runs) > 2:
                merged = [runs[0]]
                for s, e, mask in runs[1:]:
                    if merged[-1][2] == mask and s - merged[-1][1] <= args.bridge:
                        merged[-1][1] = e
                    else:
                        merged.append([s, e, mask])
                runs = merged
            for s, e, mask in runs:
                length = e - s
                if length < args.min_block_len:
                    continue
                mid = (s + e) / 2.0
                d = mid if side == "p" else total - mid
                out.write("%s\t%s\t%s\t%.1f\t%.1f\t%.1f\t%.1f\t%d\t%d\t%d\t%.1f\t%s\n" % (
                    name, arm, side, s / 1000.0, e / 1000.0, length / 1000.0, d / 1000.0,
                    popcount(mask), n_chroms_of(mask),
                    flank_narms, total / 1000.0, arms_of(mask)))
                written += 1
                if args.max_blocks and written >= args.max_blocks:
                    break
            if args.max_blocks and written >= args.max_blocks:
                break
    sys.stderr.write("blocks written: %d -> %s\n" % (written, blocks_path))


if __name__ == "__main__":
    main()
