#!/usr/bin/env python3
"""Read alignments over the window of each break (and its control windows): why does no read span it?
usage: break_loci_reads.py LIST_TSV OUT_TSV [--platform ont]   LIST columns: cluster role flank contig lo hi d len (1-based contig window)
HPRC release 2 read alignments to the same assembly (as flank_span_scan.py). Per window, over alignments overlapping it (unmapped, secondary excluded):
 n_aln, n_prim, n_supp; span1k = alignments covering window +-1 kb entirely; span5k_prim = primary alignments covering window +-5 kb (0 = a break);
 clip_in = alignments with an end inside window +-1 kb and a clip >= 500 bp at that end; mapq0 / mapq<10 share; sa_same = reads whose SA targets are the same contig within 100 kb of the window,
 sa_far = same contig farther, sa_other = other contig; read_len_median = median read length of overlapping primaries (SEQ length, 0 if hard-clipped records only)."""
import sys, re, subprocess, urllib.request, collections, statistics as st, time, datetime
LIST, OUT = sys.argv[1:3]
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics"; QC = "submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC"
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
OP = re.compile(r"(\d+)([MIDNSHP=X])")
def bam(sample):
    x = urllib.request.urlopen(f"{S3}?list-type=2&prefix={QC}/{sample}/hprc_r2/assembly_qc/read_alignments/ont/", timeout=60).read().decode()
    k = [k for k in re.findall(r"<Key>([^<]+)</Key>", x) if k.endswith(".bam")]
    if len(k) != 1: sys.exit(f"FATAL: {sample}: {len(k)} ONT BAMs")
    return f"{S3}/{k[0]}"
rows = [l.rstrip("\n").split("\t") for l in open(LIST)][1:]; bams = {}
H = "cluster role flank lo hi n_aln n_prim n_supp span1k span5k_prim clip_in mapq0 mapq_lt10 sa_same sa_far sa_other read_len_median".split()
with open(OUT, "w") as o:
    o.write("\t".join(H) + "\n")
    for cl, role, nm, ctg, lo, hi, d, ln in rows:
        lo, hi = int(lo), int(hi); sm = ctg.split("#")[0]
        if sm not in bams: bams[sm] = bam(sm)
        t0 = time.time(); r = subprocess.run(["samtools", "view", bams[sm], f"{ctg}:{lo - 5000}-{hi + 5000}"], capture_output=True, timeout=3600)
        if r.returncode: sys.exit(f"FATAL samtools {nm}: {r.stderr[-300:].decode()}")
        c = collections.Counter(); mq = []; rl = []; sa = {"same": set(), "far": set(), "other": set()}
        for l in r.stdout.decode().splitlines():
            f = l.split("\t"); fl = int(f[1])
            if fl & 0x104: continue
            pos = int(f[3]); cig = OP.findall(f[5]); ref = sum(int(n) for n, k in cig if k in "MDN=X"); end = pos + ref - 1
            if end < lo or pos > hi: continue
            c["n_aln"] += 1; supp = bool(fl & 0x800); c["n_supp" if supp else "n_prim"] += 1; mq.append(int(f[4]))
            if not supp and f[9] != "*": rl.append(len(f[9]))
            if pos <= lo - 1000 and end >= hi + 1000: c["span1k"] += 1
            if not supp and pos <= lo - 5000 and end >= hi + 5000: c["span5k_prim"] += 1
            l0 = int(cig[0][0]) if cig[0][1] in "SH" else 0; l1 = int(cig[-1][0]) if cig[-1][1] in "SH" else 0
            if (lo - 1000 <= pos <= hi + 1000 and l0 >= 500) or (lo - 1000 <= end <= hi + 1000 and l1 >= 500): c["clip_in"] += 1
            for t in f[11:]:
                if t.startswith("SA:Z:"):
                    for s in t[5:].rstrip(";").split(";"):
                        rn, p = s.split(",")[:2]
                        sa["other" if rn != ctg else "same" if abs(int(p) - lo) < 100000 else "far"].add(f[0])
        out = [cl, role, nm, lo, hi, c["n_aln"], c["n_prim"], c["n_supp"], c["span1k"], c["span5k_prim"], c["clip_in"], sum(m == 0 for m in mq), sum(m < 10 for m in mq),
               len(sa["same"]), len(sa["far"]), len(sa["other"]), int(st.median(rl)) if rl else 0]
        o.write("\t".join(map(str, out)) + "\n"); o.flush(); log(f"{cl} {role} {nm[:40]} {time.time() - t0:.1f}s aln {c['n_aln']} span5k {c['span5k_prim']}")
log(f"done {len(rows)} windows")
