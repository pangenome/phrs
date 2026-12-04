#!/usr/bin/env python3
"""Split each replaced piece into clusters of differences, for a per-cluster read vote (cluster_vote.sbatch).

usage: piece_clusters.py CHANGE_SEQS_FA NATURE_TSV GAP OUT_TSV [MIN_CLUSTERS, default 2]
Per change (both sides non-empty): edlib global alignment corrected vs released; each difference = released interval [s, e)
and corrected interval [s', e'); differences closer than GAP bp (released) form one cluster. Only pieces with >= 2 clusters
are written (MIN_CLUSTERS 1: every change; a pure insertion or deletion is one cluster = the whole piece). out (0-based, end excluded, released contig coordinates): version, change_id, sample, haplotype, contig,
cluster, n_clusters, rel_start, rel_end, differences, main (cluster with most differences), border_bp (distance to the
nearer piece border), repeat_length_only (one indel = tandem unit <= 6 bp next to itself: homopolymer/STR length), cor_seq (corrected bases replacing [rel_start, rel_end)). Log on stderr: pieces and clusters.
"""
import re, sys, edlib
FA, NAT, GAP, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]; MINC = int(sys.argv[5]) if len(sys.argv) > 5 else 2
def log(m): print(m, file=sys.stderr, flush=True)
seq, k = {}, None
for l in open(FA):
    l = l.rstrip("\n")
    if l.startswith(">"): k = l[1:]; seq[k] = []
    else: seq[k].append(l)
seq = {k: "".join(v).upper() for k, v in seq.items()}
np_, nc = 0, 0
with open(OUT, "w") as o:
    o.write("version\tchange_id\tsample\thaplotype\tcontig\tcluster\tn_clusters\trel_start\trel_end\tdifferences\tmain\tborder_bp\trepeat_length_only\tcor_seq\n")
    for l in open(NAT):
        f = l.rstrip("\n").split("\t")
        if f[0] == "version": h = f; continue
        r = dict(zip(h, f)); key = f"{r['version']}|{r['change_id']}|{r['contig']}"; a, b = seq[key + "|rel"], seq[key + "|cor"]
        if not a or not b:
            if MINC == 1:
                o.write(f"{r['version']}\t{r['change_id']}\t{r['sample']}\t{r['haplotype']}\t{r['contig']}\t1\t1\t{r['orig_start']}\t{r['orig_end']}\t1\tyes\t0\tno\t{b}\n"); np_ += 1; nc += 1
            continue
        cig = edlib.align(b, a, mode="NW", task="path")["cigar"]; i = j = 0; d = []  # i on released (a), j on corrected (b)
        for n, op in re.findall(r"(\d+)([=XID])", cig):
            n = int(n)
            if op == "=": i += n; j += n
            elif op == "X": d.append([i, i + n, j, j + n, n]); i += n; j += n
            elif op == "D": d.append([i, i + n, j, j, 1]); i += n
            else: d.append([i, i, j, j + n, 1]); j += n
        if i != len(a) or j != len(b): sys.exit(f"ERROR cigar length {key}: {i}/{len(a)} {j}/{len(b)}")
        cl = []
        for x in d:
            if cl and x[0] - cl[-1][1] < GAP: c = cl[-1]; c[1] = max(c[1], x[1]); c[3] = max(c[3], x[3]); c[4] += x[4]
            else: cl.append(list(x))
        if len(cl) < MINC: continue
        if "".join(a[p:q] for p, q in [(0, cl[0][0])] + [(cl[t][1], cl[t + 1][0]) for t in range(len(cl) - 1)] + [(cl[-1][1], len(a))]) != \
           "".join(b[p:q] for p, q in [(0, cl[0][2])] + [(cl[t][3], cl[t + 1][2]) for t in range(len(cl) - 1)] + [(cl[-1][3], len(b))]):
            sys.exit(f"ERROR sequence between clusters differs in {key}")
        mi = max(range(len(cl)), key=lambda t: cl[t][4]); os_ = int(r["orig_start"]); np_ += 1; nc += len(cl)
        def strlen(s, e, s2, e2, n):  # one indel whose inserted/deleted bases are a tandem unit (<= 6 bp) also found right next to it
            if n != 1 or (e - s) * (e2 - s2) != 0: return "no"
            u = a[s:e] or b[s2:e2]
            for k in range(1, 7):
                if len(u) % k == 0 and u == u[:k] * (len(u) // k) and (a[e:e + k] == u[:k] or a[s - k:s] == u[-k:]): return f"yes_unit{k}"
            return "no"
        for t, (s, e, s2, e2, n) in enumerate(cl):
            o.write(f"{r['version']}\t{r['change_id']}\t{r['sample']}\t{r['haplotype']}\t{r['contig']}\t{t + 1}\t{len(cl)}\t{os_ + s}\t{os_ + e}\t{n}\t{'yes' if t == mi else 'no'}\t{min(s, len(a) - e)}\t{strlen(s, e, s2, e2, n)}\t{b[s2:e2]}\n")
log(f"{np_} pieces with >= {MINC} clusters (gap {GAP} bp), {nc} clusters; wrote {OUT}")
