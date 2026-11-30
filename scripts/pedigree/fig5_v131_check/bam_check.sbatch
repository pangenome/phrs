#!/bin/bash
#SBATCH -p lowmem
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 12:00:00
# Full read of every ONT BAM
# args: WASHU, OUT_TSV
# quickcheck sees only header and EOF
set -uo pipefail
D=$1; OUT=$2; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
# ONT alignments are CRAM 3.1 since 2026-11-30 (the BAMs were removed): -T needs the reference of the CRAM, washu_v131/cram_refs/norm_<v>.<person>.fa.gz (person = the onPANxxx target in the name, else the read owner)
cramref () { local f=${1##*/} p v; [[ $f =~ \.(v11|v131)\.cram$ ]] || { echo "ERROR cramref: no version in $1" >&2; return 1; }; v=${BASH_REMATCH[1]}; if [[ $f =~ on(PAN0[0-9]+) ]]; then p=${BASH_REMATCH[1]}; else p=$(echo $f | cut -d. -f2); fi; echo /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/cram_refs/norm_$v.$p.fa.gz; }
tflag () { case $1 in *.cram) echo -T $(cramref $1);; esac; }
log () { echo "[$(date -Is)] $*"; }
log "BAMs $(ls ont/*.cram | wc -l) on $(hostname)"
echo -e "bam\tstatus\trecords\tprimary\tprimary_q20" > $OUT
for b in ont/*.cram; do
  st=OK; n=$($S view -c -@ 2 $(tflag $b) $b 2>$OUT.err) || st=READ_ERROR
  [ -s $OUT.err ] && st=READ_ERROR
  [ $st = OK ] && { p=$($S view -c -@ 2 -F 0x904 $(tflag $b) $b); q=$($S view -c -@ 2 -F 0x904 -q 20 $(tflag $b) $b); } || { n=NA; p=NA; q=NA; }
  echo -e "$(basename $b)\t$st\t$n\t$p\t$q" >> $OUT; log "$(basename $b) $st $n"
done
rm -f $OUT.err
log "done: $(grep -c READ_ERROR $OUT) READ_ERROR of $(($(wc -l < $OUT) - 1))"
