#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 6:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J p1vcf
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/p1vcf.%x.%j.log
# VCF of every base difference v1.3.1 -> v1.3.1-patch1 for one sample (patch1_vcf.py), bgzip + index, and the check that the VCF is complete:
# bcftools consensus of the released haplotype with it must equal the patch1 FASTA contig by contig; the consensus chain (released -> patch1)
# is kept for liftover. out: release_v1.3.1-patch1/vcf/SM.hap{1,2}.vcf.gz(.csi), chain/SM.hap{1,2}.v1.3.1_to_patch1.chain.
# usage: sbatch patch1_vcf.sbatch SM
set -euxo pipefail
SM=$1; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; T=$D/scripts_tmp; P=$D/release_v1.3.1-patch1; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BCF=/gnu/store/z0030n89k5wdgz9s3lr54rwxnh9gqgzj-bcftools-1.21/bin/bcftools
FD=$(awk -F'\t' -v s=$SM '$2 == s {print $3}' $T/g1_finals_patch1.tsv); [ -n "$FD" ] || { echo "ERROR no final for $SM"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/p1vcf.$SM.XXXX); export TMPDIR=$W
trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT
mkdir -p $P/vcf $P/chain; log () { echo "[$(date -Is)] $*"; }; log "start $SM on $(hostname): final $FD"
python3 $T/patch1_vcf.py $S $T/wfa2-49c255d/wfa2_global $D $SM $FD $P/tables/v131p1.$SM.changes.tsv $P/tables/v131p1.$SM.family_sites.tsv $W/$SM
for h in 1 2; do
  $BCF view -Oz -o $W/$SM.hap$h.vcf.gz $W/$SM.hap$h.vcf; $BCF index $W/$SM.hap$h.vcf.gz
  $BCF consensus -f norm_v131/$SM#$h.fa.gz -c $W/$SM.hap$h.chain $W/$SM.hap$h.vcf.gz > $W/cons.fa
  python3 - $W/cons.fa $FD/$SM#$h.fa.gz $S <<'PY'
import subprocess, sys
cons, fin, S = sys.argv[1:4]; a = {}; n = None
for l in open(cons):
    if l.startswith(">"): n = l[1:].split()[0]; a[n] = []
    else: a[n].append(l.strip().upper())
names = [l.split("\t")[0] for l in open(fin + ".fai")]
if sorted(a) != sorted(names): sys.exit(f"ERROR contig sets differ: {sorted(set(a) ^ set(names))}")
bad = [c for c in names if "".join(a[c]) != "".join(subprocess.run([S, "faidx", fin, c], capture_output=True, text=True, check=True).stdout.split("\n")[1:]).upper()]
if bad: sys.exit(f"ERROR consensus differs from {fin} in {bad}")
print(f"consensus equals {fin}: {len(names)} of {len(names)} contigs", file=sys.stderr)
PY
  cp $W/$SM.hap$h.vcf.gz $W/$SM.hap$h.vcf.gz.csi $P/vcf/; cp $W/$SM.hap$h.chain $P/chain/$SM.hap$h.v1.3.1_to_patch1.chain
  log "$SM hap$h: $($BCF view -H $W/$SM.hap$h.vcf.gz | wc -l) records, consensus = patch1, chain $(grep -c '^chain' $W/$SM.hap$h.chain) blocks"
done; log "DONE $SM"
