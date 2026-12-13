#!/bin/bash
# v1.3.2 second round on the haplotypes given (round2.py lift -> hifi_check HiFi -> ONT for long_low -> short_rule -> round2.py edits ->
# edit_kmers.py (k-mer worse dropped) -> bcftools consensus on v132_work/full/HAP.fa -> length check), then Merqury per person when both
# haplotypes of a person are done. usage: round2.sh CORES HAP [HAP ...]   out: v132_work/round2/
# Env BASE, ILLDIR, PIECES: see round2.py (PAN028#2 on the version with the reassembly pieces). WD: root dir (default washu_v131). QV=0: no Merqury.
set -euxo pipefail
C=$1; shift; D=${WD:-/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131}; cd $D; R2=${R2:-round2}; O=v132_work/$R2; mkdir -p $O v132_work/qv_in/$R2  # R2/R2TAG: output dir and Merqury tag (trial runs)
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BC=/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools
BG=/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip; B=${BASE:-v132_work/full}; log(){ echo "[$(date -Is)] $*"; }
for H in "$@"; do
  SM=${H%#*}; log "start $H"
  taskset -c $C python3 scripts_tmp/round2.py lift $H $O
  taskset -c $C python3 scripts_tmp/hifi_check.py $O/$H.blood131.tsv longmap/$SM.hifi_blood.cram longref/$SM.dip.fa $S $O/$H.hifi_blood
  awk -F'\t' 'NR == 1 || ($12 == 1 && $8 >= 20 && $10 >= 20 && $NF == "long_low")' $O/$H.hifi_blood.tsv | cut -f1-16 > $O/$H.longlow.tsv
  taskset -c $C python3 scripts_tmp/hifi_check.py $O/$H.longlow.tsv longmap/$SM.ont_duplex.cram longref/$SM.dip.fa $S $O/$H.longlow.ont
  taskset -c $C python3 scripts_tmp/short_rule.py $O/$H.hifi_blood.tsv $O/$H.longlow.ont.tsv illumina/ref/$H.decoy.fa $S $O/$H.rule
  cat $O/$H.rule.summary.tsv
  taskset -c $C python3 scripts_tmp/round2.py edits $H $O
  taskset -c $C python3 scripts_tmp/edit_kmers.py $H $O/$H.edits.vcf.gz $B/$H.fa $O/$H.kmers
  cat $O/$H.kmers.summary.tsv
  python3 - $H $O <<'PY'
import sys, csv, gzip
H, O = sys.argv[1:3]; w = {(r["contig"], r["pos"]) for r in csv.DictReader(open(f"{O}/{H}.kmers.tsv"), delimiter="\t") if r["call"] == "worse"}
with open(f"{O}/{H}.final.vcf", "w") as f:
    for l in gzip.open(f"{O}/{H}.edits.vcf.gz", "rt"):
        if l[0] == "#" or (l.split("\t")[0], l.split("\t")[1]) not in w: f.write(l)
print(f"k-mer worse dropped: {len(w)}", file=sys.stderr)
PY
  $BG -f $O/$H.final.vcf; $BC index -t $O/$H.final.vcf.gz
  $BC consensus -f $B/$H.fa -c $O/$H.chain -o $O/$H.fa $O/$H.final.vcf.gz; $S faidx $O/$H.fa
  python3 - $H $O $B <<'PY'
import sys, gzip, collections
H, O, B = sys.argv[1:4]; d = collections.Counter(); n = 0
for l in gzip.open(f"{O}/{H}.final.vcf.gz", "rt"):
    if l[0] != "#": x = l.split("\t"); d[x[0]] += len(x[4]) - len(x[3]); n += 1
a = {l.split()[0]: int(l.split()[1]) for l in open(f"{B}/{H}.fa.fai")}; b = {l.split()[0]: int(l.split()[1]) for l in open(f"{O}/{H}.fa.fai")}
bad = [c for c in a if b[c] != a[c] + d[c]]
if bad: sys.exit(f"ERROR length check failed on {bad}")
print(f"{H}: {n} edits applied, length check OK", file=sys.stderr)
PY
  $BG -@ 8 -c $O/$H.fa > v132_work/qv_in/$R2/$H.fa.gz
  log "DONE $H"
  o=$([ ${H#*#} = 1 ] && echo 2 || echo 1)
  if [ "${QV:-1}" = 1 ] && [ -s v132_work/qv_in/$R2/$SM#$o.fa.gz ]; then log "Merqury $SM"; SLURM_CPUS_PER_TASK=8 taskset -c $C bash scripts_tmp/merqury_run.sbatch $D $SM v132_work/qv_in/$R2 ${R2TAG:-v132r2}; cat merqury/${R2TAG:-v132r2}/$SM/$SM.qv; fi
done
log "ALL DONE"
