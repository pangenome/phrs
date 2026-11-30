#!/usr/bin/env python3
"""Align the first WIN bp (telomere first) of every flank of break_loci.tsv, and of the CHM13 flank of the same arm, to that CHM13 arm end.
usage: break_loci_align.py LIST_TSV OUTDIR [WIN]   needs samtools and minimap2 in PATH; flanks: hprcv2.telo_5Mb_trimmed.all.fa.gz (5 Mb, p arm: telomere at the start, q arm: at the end)
Per arm: OUTDIR/<arm>.query.fa (names cluster|role|sample#hap#contig, telomere first, q arms reverse-complemented), OUTDIR/<arm>.ref.fa (CHM13), OUTDIR/<arm>.paf
(minimap2 -x asm20 -c --eqx -N 20 -p 0.1, all chains kept)."""
import sys, re, subprocess, collections, os, datetime
LIST, OUT = sys.argv[1:3]; WIN = int(sys.argv[3]) if len(sys.argv) > 3 else 550000
F = "/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/hprcv2.telo_5Mb_trimmed.all.fa.gz"
log = lambda m: print(f"[{datetime.datetime.now():%F %T}] {m}", file=sys.stderr, flush=True)
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(F + ".fai")}
NAME = re.compile(r"^([^#]+#[^#]+)#([^:]+):(\d+)-(\d+)_(chr[0-9XY]+)_(parm|qarm)$")
arm = lambda n: (lambda m: m.group(5)[3:] + m.group(6)[0])(NAME.match(n))
def get(nm, label):
    q = nm.endswith("_qarm"); n = L[nm]; reg = f"{nm}:{max(1, n - WIN + 1)}-{n}" if q else f"{nm}:1-{min(n, WIN)}"
    r = subprocess.run(["samtools", "faidx"] + (["-i"] if q else []) + [F, reg], capture_output=True, text=True)
    if r.returncode: sys.exit(f"FATAL samtools {reg}: {r.stderr[-300:]}")
    return f">{label}\n" + "".join(r.stdout.split("\n", 1)[1])
os.makedirs(OUT, exist_ok=True); rows = [l.rstrip("\n").split("\t") for l in open(LIST)][1:]; by = collections.defaultdict(list)
for cl, role, nm, *_ in rows: by[arm(nm)].append((cl, role, nm))
for a, lst in sorted(by.items()):
    chm = [n for n in L if n.startswith("CHM13#0#") and arm(n) == a]
    if len(chm) != 1: sys.exit(f"FATAL {a}: {len(chm)} CHM13 flanks")
    open(f"{OUT}/{a}.ref.fa", "w").write(get(chm[0], "CHM13"))
    with open(f"{OUT}/{a}.query.fa", "w") as o:
        for cl, role, nm in lst: o.write(get(nm, f"{cl}|{role}|{NAME.match(nm).group(1)}#{NAME.match(nm).group(2)}"))
    log(f"{a}: {len(lst)} queries, ref {chm[0]}")
    r = subprocess.run(["minimap2", "-x", "asm20", "-c", "--eqx", "-N", "20", "-p", "0.1", "-t", "8", f"{OUT}/{a}.ref.fa", f"{OUT}/{a}.query.fa"], capture_output=True, text=True)
    if r.returncode: sys.exit(f"FATAL minimap2 {a}: {r.stderr[-300:]}")
    open(f"{OUT}/{a}.paf", "w").write(r.stdout); log(f"{a}: {len(r.stdout.splitlines())} PAF records")
log("done")
