#!/bin/bash
# All-to-one short-read reference for one released v1.3.1 haplotype (HG002 Q100, Hansen et al. Cell 2026 STAR Methods): the haplotype
# + the other haplotype's sex chromosome as decoy when it differs (PAN011) + chrM (CHM13) + EBV (AJ507799.2), with bwa 0.7.17 index.
# Built in /scratch, copied to illumina/ref/SM#H.decoy.fa{,.fai,.amb,.ann,.bwt,.pac,.sa}, md5 read back from moosefs.
# usage: bash make_short_ref.sh SM H   (lambda01)
set -euxo pipefail
I=${ILL:-illumina}; A=${ASM:-norm_v131}; LP=${LOGP:-}  # v1.3.2 re-alignment: ILL=illumina_v132 ASM=v132_work/norm LOGP=v132.
SM=$1; H=$2; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; B=$HOME/.guix-profile/bin/bwa; R=$I/ref/$SM#$H.decoy.fa
[ -e $R.sa ] && { echo "ERROR $R.sa exists"; exit 1; }
mkdir -p $I/ref /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/shortref.$SM.$H.XXXX)
log () { echo "[$(date -Is)] $*"; }; log "start $SM hap $H on $(hostname), $($B 2>&1 | grep Version), scratch $W"
O2=$([ $H = 1 ] && echo 2 || echo 1); X1=$(cut -f1 $A/$SM#$H.fa.gz.fai | grep -E '#chr[XY]$'); X2=$(cut -f1 $A/$SM#$O2.fa.gz.fai | grep -E '#chr[XY]$')
{ zcat $A/$SM#$H.fa.gz
  if [ "${X1##*#}" != "${X2##*#}" ]; then $S faidx $A/$SM#$O2.fa.gz $X2 | sed "1s/.*/>decoy#$SM#$O2#${X2##*#}/"; fi
  zcat mito/chm13_chrM.fa.gz | sed '1s/.*/>decoy#chrM/'; sed '1s/.*/>decoy#EBV_AJ507799.2/' mito/EBV_AJ507799.2.fa; } > $W/ref.fa
grep '^>' $W/ref.fa | tr '\n' ' '; echo; [ $(grep -c '^>' $W/ref.fa) -ge 25 ] || { echo "ERROR fewer than 25 sequences"; exit 1; }
$S faidx $W/ref.fa; log "reference: $(wc -l < $W/ref.fa.fai) sequences, $(awk '{s += $2} END {print s}' $W/ref.fa.fai) bp"
$B index $W/ref.fa 2> $W/index.log; tail -2 $W/index.log; log "bwa index done"
for e in "" .fai .amb .ann .bwt .pac .sa; do
  cp $W/ref.fa$e $R$e.part; a=$(md5sum < $W/ref.fa$e | cut -c1-32); b=$(md5sum < $R$e.part | cut -c1-32)
  [ "$a" = "$b" ] || { echo "ERROR md5 $R$e"; exit 1; }; mv $R$e.part $R$e; done
log "DONE $R"
