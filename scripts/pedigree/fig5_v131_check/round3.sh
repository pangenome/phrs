#!/bin/bash
# v1.3.2 third round on the haplotypes given (round3.py prep: candidates round 2 could not lift, long reads re-aligned to +- 30 kb windows of
# the base -> hifi_check HiFi -> ONT for long_low -> short_rule -> round3.py edits -> edit_kmers (k-mer worse dropped)), then round-2 +
# round-3 edits together by bcftools consensus on the base -> length check -> Merqury per person when both haplotypes are done.
# usage: round3.sh CORES HAP [HAP ...]   out: v132_work/round3/   env QV=0: no Merqury; WD root (default washu_v131)
set -euxo pipefail
C=$1; shift; D=${WD:-/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131}; cd $D; O=v132_work/round3; mkdir -p $O v132_work/qv_in/round3
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BC=/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools
BG=/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip; log(){ echo "[$(date -Is)] $*"; }
for H in "$@"; do
  SM=${H%#*}; log "start $H"
  if [ -s v132_work/reasm_applied/$H.fa.report.tsv ]; then export BASE=v132_work/reasm_applied ILLDIR=illumina_r2 PIECES=v132_work/reasm_applied/$H.fa.report.tsv
  else export BASE=v132_work/full ILLDIR=illumina_v132; unset PIECES; fi
  CORES=$C python3 scripts_tmp/round3.py prep $H $O
  taskset -c $C python3 scripts_tmp/hifi_check.py $O/$H.cand.tsv $O/$H.hifi_blood.bam $O/$H.windows.fa $S $O/$H.hifi_blood
  awk -F'\t' 'NR == 1 || ($12 == 1 && $8 >= 20 && $10 >= 20 && $NF == "long_low")' $O/$H.hifi_blood.tsv | cut -f1-16 > $O/$H.longlow.tsv
  taskset -c $C python3 scripts_tmp/hifi_check.py $O/$H.longlow.tsv $O/$H.ont_duplex.bam $O/$H.windows.fa $S $O/$H.longlow.ont
  taskset -c $C python3 scripts_tmp/short_rule.py $O/$H.hifi_blood.tsv $O/$H.longlow.ont.tsv $O/$H.windows.fa $S $O/$H.rule
  cat $O/$H.rule.summary.tsv
  taskset -c $C python3 scripts_tmp/round3.py edits $H $O
  taskset -c $C python3 scripts_tmp/edit_kmers.py $H $O/$H.edits.vcf.gz $BASE/$H.fa $O/$H.kmers
  cat $O/$H.kmers.summary.tsv
  python3 - $H $O <<'PY'
import sys, csv, gzip
H, O = sys.argv[1:3]; w = {(r["contig"], r["pos"]) for r in csv.DictReader(open(f"{O}/{H}.kmers.tsv"), delimiter="\t") if r["call"] == "worse"}
r2 = [l for l in gzip.open(f"v132_work/round2/{H}.final.vcf.gz", "rt") if l[0] != "#"]; r3 = []
hdr = [l for l in gzip.open(f"{O}/{H}.edits.vcf.gz", "rt") if l[0] == "#"]
for l in gzip.open(f"{O}/{H}.edits.vcf.gz", "rt"):
    if l[0] != "#" and (l.split("\t")[0], l.split("\t")[1]) not in w: r3.append(l)
ctg = {l.split("\t")[0] for l in r2 + r3}; fai = {l.split("\t")[0]: l.split("\t")[1] for l in open(f"{__import__('os').environ['BASE']}/{H}.fa.fai")}
with open(f"{O}/{H}.final.vcf", "w") as f:
    f.write("".join(h for h in hdr if not h.startswith("##contig") and not h.startswith("#CHROM")))
    for c in sorted(ctg): f.write(f"##contig=<ID={c},length={fai[c]}>\n")
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for l in sorted(r2 + r3, key=lambda l: (l.split("\t")[0], int(l.split("\t")[1]))): f.write(l)
print(f"k-mer worse dropped: {len(w)}; round-2 edits {len(r2)}, round-3 edits {len(r3)}", file=sys.stderr)
PY
  $BG -f $O/$H.final.vcf; $BC index -t $O/$H.final.vcf.gz
  $BC consensus -f $BASE/$H.fa -c $O/$H.chain -o $O/$H.fa $O/$H.final.vcf.gz; $S faidx $O/$H.fa
  python3 - $H $O $BASE <<'PY'
import sys, gzip, collections
H, O, B = sys.argv[1:4]; d = collections.Counter(); n = 0
for l in gzip.open(f"{O}/{H}.final.vcf.gz", "rt"):
    if l[0] != "#": x = l.split("\t"); d[x[0]] += len(x[4]) - len(x[3]); n += 1
a = {l.split()[0]: int(l.split()[1]) for l in open(f"{B}/{H}.fa.fai")}; b = {l.split()[0]: int(l.split()[1]) for l in open(f"{O}/{H}.fa.fai")}
bad = [c for c in a if b[c] != a[c] + d[c]]
if bad: sys.exit(f"ERROR length check failed on {bad}")
print(f"{H}: {n} edits applied (rounds 2 + 3), length check OK", file=sys.stderr)
PY
  $BG -@ 8 -c $O/$H.fa > v132_work/qv_in/round3/$H.fa.gz
  log "DONE $H"
  o=$([ ${H#*#} = 1 ] && echo 2 || echo 1)
  if [ "${QV:-1}" = 1 ] && [ -s v132_work/qv_in/round3/$SM#$o.fa.gz ]; then log "Merqury $SM"; SLURM_CPUS_PER_TASK=8 taskset -c $C bash scripts_tmp/merqury_run.sbatch $D $SM v132_work/qv_in/round3 v132r3; cat merqury/v132r3/$SM/$SM.qv; fi
done
log "ALL DONE"
