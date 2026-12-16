#!/bin/bash
# Diploid long-read reference for one person (HG002 Q100: long reads to the whole diploid with winnowmap2): released v1.3.1 hap1 + hap2
# (norm_v131, PanSN names) + chrM (CHM13) + EBV (AJ507799.2) as decoys, and the Winnowmap repetitive 15-mer list (meryl count k=15,
# print greater-than distinct=0.9998, Winnowmap README). out: longref/SM.dip.fa (+fai) and longref/SM.rep15.txt, md5 read back.
# usage: [ASM=DIR LREF=DIR] bash make_diploid_ref.sh SM THREADS   (lambda01; 2026-12-16 v1.3.2 fix: ASM=release_v1.3.2/assemblies LREF=fix/longref)
set -euxo pipefail
SM=$1; T=$2; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
A=${ASM:-norm_v131}; LR=${LREF:-longref}; WM="apptainer exec -B /moosefs,/scratch,/mnt/nvme3n1 $D/containers/winnowmap_2.03.sif"; O=$LR/$SM.dip.fa
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $LR; W=$(mktemp -d /scratch/$USER/tmp/phrs/dipref.$SM.XXXX)
log () { echo "[$(date -Is)] $*"; }; log "start $SM on $(hostname), assemblies $A, out $LR, $T threads, $($WM winnowmap --version)"
{ zcat $A/$SM#1.fa.gz $A/$SM#2.fa.gz; zcat mito/chm13_chrM.fa.gz | sed '1s/.*/>decoy#chrM/'; sed '1s/.*/>decoy#EBV_AJ507799.2/' mito/EBV_AJ507799.2.fa; } > $W/dip.fa
$S faidx $W/dip.fa; log "reference: $(wc -l < $W/dip.fa.fai) sequences, $(awk '{s += $2} END {print s}' $W/dip.fa.fai) bp"
[ $(wc -l < $W/dip.fa.fai) -eq 48 ] || { echo "ERROR expected 48 sequences (2 x 23 + chrM + EBV)"; exit 1; }
cd $W; $WM meryl count k=15 threads=$T output merylDB dip.fa > meryl.log 2>&1; $WM meryl print greater-than distinct=0.9998 merylDB > rep15.txt 2>> meryl.log
log "repetitive 15-mers: $(wc -l < rep15.txt)"; cd $D
for f in dip.fa dip.fa.fai rep15.txt; do t=$LR/$SM.$f; [ $f = rep15.txt ] && t=$LR/$SM.rep15.txt
  cp $W/$f $t.part; [ "$(md5sum < $W/$f | cut -c1-32)" = "$(md5sum < $t.part | cut -c1-32)" ] || { echo "ERROR md5 $t"; exit 1; }; mv $t.part $t; done
rm -r $W; log "DONE $O"
