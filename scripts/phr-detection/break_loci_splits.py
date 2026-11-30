#!/usr/bin/env python3
"""Split reads over each break window: how do the parts of a read that spans the window relate on the assembly?
usage: break_loci_splits.py LIST_TSV OUT_TSV   (LIST: break_loci.tsv; only role 'break' rows are used, same HPRC ONT BAMs as break_loci_reads.py)
Per read with an SA tag whose primary or supplementary alignment overlaps the window +-5 kb: its alignment parts (contig, ref start, ref end, strand, read start, read end in the
original read orientation), ordered by read position. Each pair of consecutive parts is one event: type = 'inv' (strands differ), 'other_contig', 'del' (same strand, next part starts
after the previous ends on the assembly: the read lacks assembly sequence), 'dup' (next part starts before the previous ends: the read repeats assembly sequence), 'colinear' (|gap| < 50 bp);
gap = next start - previous end (bp, signed), readgap = read bases between the two parts (unaligned), dist = distance of the junction (previous end) from the window start (bp, signed)."""
import sys, re, subprocess, urllib.request, datetime
LIST, OUT = sys.argv[1:3]
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics"; QC = "submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC"
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
OP = re.compile(r"(\d+)([MIDNSHP=X])")
def bam(sample):
    x = urllib.request.urlopen(f"{S3}?list-type=2&prefix={QC}/{sample}/hprc_r2/assembly_qc/read_alignments/ont/", timeout=60).read().decode()
    k = [k for k in re.findall(r"<Key>([^<]+)</Key>", x) if k.endswith(".bam")]
    if len(k) != 1: sys.exit(f"FATAL {sample}: {len(k)} ONT BAMs")
    return f"{S3}/{k[0]}"
def part(ctg, pos, strand, cig):
    c = OP.findall(cig); ref = sum(int(n) for n, k in c if k in "MDN=X"); q = sum(int(n) for n, k in c if k in "MIS=X")
    l0 = int(c[0][0]) if c[0][1] in "SH" else 0; l1 = int(c[-1][0]) if c[-1][1] in "SH" else 0
    tot = l0 + sum(int(n) for n, k in c if k in "MI=X") + l1  # read length incl. hard clips
    rs, re_ = (l0, tot - l1) if strand == "+" else (l1, tot - l0)  # read coordinates in the original read orientation
    return (ctg, pos, pos + ref - 1, strand, rs, re_)
rows = [l.rstrip("\n").split("\t") for l in open(LIST)][1:]; rows = [r for r in rows if r[1] == "break"]; bams = {}; n = 0
with open(OUT, "w") as o:
    o.write("cluster\tflank\twin_lo\twin_hi\tread\tnparts\ttype\tgap\treadgap\tdist\tmapq_min\n")
    for cl, role, nm, ctg, lo, hi, d, ln in rows:
        lo, hi = int(lo), int(hi); sm = ctg.split("#")[0]; bams.setdefault(sm, bam(sm))
        r = subprocess.run(["samtools", "view", bams[sm], f"{ctg}:{lo - 5000}-{hi + 5000}"], capture_output=True, timeout=3600)
        if r.returncode: sys.exit(f"FATAL {nm}: {r.stderr[-300:].decode()}")
        seen = set()
        for l in r.stdout.decode().splitlines():
            f = l.split("\t"); fl = int(f[1])
            if fl & 0x104 or f[0] in seen: continue
            sa = [t for t in f[11:] if t.startswith("SA:Z:")]
            if not sa: continue
            seen.add(f[0]); strand = "-" if fl & 16 else "+"; P = [part(ctg, int(f[3]), strand, f[5])]; mq = [int(f[4])]
            for s in sa[0][5:].rstrip(";").split(";"):
                rn, p, st, cg, m = s.split(",")[:5]; P.append(part(rn, int(p), st, cg)); mq.append(int(m))
            P.sort(key=lambda x: x[4])
            if not any(x[0] == ctg and x[2] >= lo - 5000 and x[1] <= hi + 5000 for x in P): continue
            for a, b in zip(P, P[1:]):
                t = "other_contig" if a[0] != b[0] else "inv" if a[3] != b[3] else None
                gap = b[1] - a[2] if a[3] == "+" else a[1] - b[2]  # forward read: next starts after previous end; reverse read: order on the assembly is mirrored
                if t is None: t = "colinear" if abs(gap) < 50 else "del" if gap > 0 else "dup"
                o.write(f"{cl}\t{nm}\t{lo}\t{hi}\t{f[0]}\t{len(P)}\t{t}\t{gap if t in ('del','dup','colinear') else ''}\t{b[4] - a[5]}\t{(a[2] if a[3] == '+' else a[1]) - lo}\t{min(mq)}\n")
        o.flush(); log(f"{cl} {nm[:40]} reads with SA {len(seen)}")
log("done")
