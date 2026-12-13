#!/usr/bin/env python3
"""Merge the short-read corrections of one haplotype and apply them (v1.3.2 step 3).
usage: apply_edits.py HAP SAMTOOLS BCFTOOLS BGZIP OUT_DIR [full]
Edits (all on HAP's own contigs, 1-based VCF anchor positions of the all-to-one reference illumina/ref/HAP.decoy.fa):
  rule  = illumina/concord/HAP.rule.tsv rows with decision correct_* (ref -> alt)
  multi = illumina/concord/HAP.multi.tsv rows with decision correct_multi (ref -> new_alt)
  het   = illumina/concord/HAP.het_parent_reads.tsv rows with verdict pass (ref -> alt), children only (file absent for PAN010/PAN011)
With "full" (v1.3.2 rules of 2026-12-08) also:
  paralog guard = drop edits flagged dup in v132_work/longdv/HAP.tsv unless HiFi or ONT is agree/weak and neither is opposite and not both ref
  long  = v132_work/long_only/HAP.kmers.tsv rows (HiFi AND ONT 1/1 GQ>=20) whose Illumina k-mer call is not worse
  patch1 = release_v1.3.1-patch1/for_collaborators/SM_hapN.v1.3.1_to_patch1.vcf.gz (v1.3.1 coordinates); any other edit within 50 bp of a
           patch1 change is dropped (patch1 wins) and listed in the conflicts file
Two edits whose REF spans overlap are both dropped and listed in OUT_DIR/HAP.conflicts.tsv. The REF of every edit must equal the assembly.
Then bcftools consensus on the own contigs -> OUT_DIR/HAP.fa and OUT_DIR/HAP.chain (v1.3.1 -> v1.3.2 coordinates). Check: per contig, new
length = old length + sum(len(alt) - len(ref)) of the applied edits, else exit 1.
"""
import collections, csv, gzip, os, subprocess, sys, time
H, ST, BC, BG, O = sys.argv[1:6]; os.makedirs(O, exist_ok=True); C = "illumina/concord"; R = f"illumina/ref/{H}.decoy.fa"
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
log(f"start {H} -> {O}")
E = []
for r in csv.DictReader(open(f"{C}/{H}.rule.tsv"), delimiter="\t"):
    if r["decision"].startswith("correct_"): E.append((r["contig"], int(r["pos"]), r["ref"], r["alt"], "rule_" + r["decision"][8:]))
for r in csv.DictReader(open(f"{C}/{H}.multi.tsv"), delimiter="\t"):
    if r["decision"] == "correct_multi": E.append((r["contig"], int(r["pos"]), r["ref"], r["new_alt"], "multi"))
hp = f"{C}/{H}.het_parent_reads.tsv"
if os.path.exists(hp):
    for r in csv.DictReader(open(hp), delimiter="\t"):
        if r["verdict"] == "pass": E.append((r["contig"], int(r["pos"]), r["ref"], r["alt"], "het_phased"))
FULL = len(sys.argv) > 6 and sys.argv[6] == "full"
if FULL:
    g = {}
    for r in csv.DictReader(open(f"v132_work/longdv/{H}.tsv"), delimiter="\t"):
        g[(r["contig"], int(r["pos"]))] = r["dup"] == "unique" or ((r["hifi"] in ("agree", "weak") or r["ont"] in ("agree", "weak")) and "opposite" not in (r["hifi"], r["ont"]) and not r["hifi"] == r["ont"] == "ref")
    miss = [e for e in E if (e[0], e[1]) not in g]
    if miss: log(f"ERROR {len(miss)} edits missing from the long DV table, first {miss[:3]}"); sys.exit(1)
    n0 = len(E); E = [e for e in E if g[(e[0], e[1])]]; log(f"paralog guard dropped {n0 - len(E):,} dup edits without long-read support")
    lk = list(csv.DictReader(open(f"v132_work/long_only/{H}.kmers.tsv"), delimiter="\t"))
    E += [(r["contig"], int(r["pos"]), r["ref"], r["alt"], "long_both") for r in lk if r["call"] != "worse"]
    log(f"long-only: {len(lk)} candidates, {sum(r['call'] == 'worse' for r in lk)} dropped as k-mer worse")
    sm, hn = H.split("#"); P = []
    for l in gzip.open(f"release_v1.3.1-patch1/for_collaborators/{sm}_hap{hn}.v1.3.1_to_patch1.vcf.gz", "rt"):
        if l[0] != "#": x = l.split("\t"); P.append((f"{H}#{x[0].split('.')[1]}", int(x[1]), x[3], x[4], "patch1"))
    pz = collections.defaultdict(list)
    for p in P: pz[p[0]].append((p[1], p[1] + len(p[2]) - 1))
    near = [e for e in E if any(a - 50 <= e[1] + len(e[2]) - 1 and e[1] <= b + 50 for a, b in pz[e[0]])]
    with open(f"{O}/{H}.near_patch1.tsv", "w") as f:
        f.write("contig\tpos\tref\talt\tsource\n"); [f.write("\t".join(map(str, e)) + "\n") for e in near]
    ns = set(near); E = [e for e in E if e not in ns] + P; log(f"patch1: {len(P)} changes added, {len(near)} edits within 50 bp dropped")
log(f"edits loaded: {dict(collections.Counter(e[4] for e in E))}, total {len(E):,}")
own = [l.split("\t")[0] for l in open(f"{R}.fai") if l.startswith(f"{H}#chr")]
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{R}.fai")}
fa = f"{O}/{H}.v131.own.fa"; subprocess.run([ST, "faidx", R, "-o", fa] + own, check=True); subprocess.run([ST, "faidx", fa], check=True)
seq = {}; cur = None
for l in open(fa):
    if l[0] == ">": cur = l[1:].split()[0]; seq[cur] = []
    else: seq[cur].append(l.strip())
seq = {k: "".join(v).upper() for k, v in seq.items()}
bad = [e for e in E if e[0] not in seq or seq[e[0]][e[1] - 1:e[1] - 1 + len(e[2])] != e[2].upper()]
if bad: log(f"ERROR {len(bad)} edits whose REF differs from the assembly, first {bad[:3]}"); sys.exit(1)
E.sort(key=lambda e: (e[0], e[1])); drop = set()
for i in range(1, len(E)):
    a, b = E[i - 1], E[i]
    if a[0] == b[0] and b[1] <= a[1] + len(a[2]) - 1: drop.update((i - 1, i))
with open(f"{O}/{H}.conflicts.tsv", "w") as f:
    f.write("contig\tpos\tref\talt\tsource\n")
    for i in sorted(drop): f.write("\t".join(map(str, E[i])) + "\n")
K = [e for i, e in enumerate(E) if i not in drop]
log(f"overlapping edits dropped {len(drop):,}; kept {dict(collections.Counter(e[4] for e in K))}, total {len(K):,}")
v = f"{O}/{H}.edits.vcf"
with open(v, "w") as f:
    f.write("##fileformat=VCFv4.2\n##INFO=<ID=SRC,Number=1,Type=String,Description=\"Correction rule\">\n")
    for c in own: f.write(f"##contig=<ID={c},length={L[c]}>\n")
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for e in K: f.write(f"{e[0]}\t{e[1]}\t.\t{e[2]}\t{e[3]}\t.\tPASS\tSRC={e[4]}\n")
subprocess.run([BG, "-f", v], check=True); subprocess.run([BC, "index", "-t", f"{v}.gz"], check=True)
subprocess.run([BC, "consensus", "-f", fa, "-c", f"{O}/{H}.chain", "-o", f"{O}/{H}.fa", f"{v}.gz"], check=True)
subprocess.run([ST, "faidx", f"{O}/{H}.fa"], check=True)
NL = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{O}/{H}.fa.fai")}; d = collections.Counter()
for e in K: d[e[0]] += len(e[3]) - len(e[2])
wrong = [c for c in own if NL.get(c) != L[c] + d[c]]
if wrong: log(f"ERROR length check failed on {wrong[:5]}"); sys.exit(1)
log(f"length check ok on {len(own)} contigs: {sum(L[c] for c in own):,} -> {sum(NL[c] for c in own):,} bp ({sum(d.values()):+,})")
log(f"DONE {H}")
