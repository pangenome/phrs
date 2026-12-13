#!/bin/bash
# Parabricks 4.7.1 deepvariant (shortread mode, default model; chosen 2026-12-07 after the chr20 test against DeepVariant 1.10, pb_dv_test.sh)
# on one all-to-one short-read CRAM illumina/cram/SM#H.SRC.cram, calling only the haplotype's own contigs (SM#H#chr*, not the decoys).
# The reference is a scratch copy of illumina/ref/SM#H.decoy.fa without its empty last line (Parabricks stops on it), names and lengths checked.
# usage: bash pb_dv.sh SM H SRC GPU CORES   (lambda01). out: illumina/dv/SM#H.SRC.pb.{vcf.gz,g.vcf.gz}(+.tbi), md5 read back
set -euxo pipefail
I=${ILL:-illumina}; A=${ASM:-norm_v131}; LP=${LOGP:-}  # v1.3.2 re-alignment: ILL=illumina_v132 ASM=v132_work/norm LOGP=v132.
SM=$1; H=$2; SRC=$3; G=$4; C=$5; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=$I/dv; T=$SM#$H.$SRC.pb
R=$I/ref/$SM#$H.decoy.fa; B=$I/cram/$SM#$H.$SRC.cram; SIF=containers/parabricks_4.7.1-1.sif; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
log () { echo "[$(date -Is)] $*"; }; for f in $R $R.fai $B $B.crai $SIF; do [ -s $f ] || { echo "ERROR missing $f"; exit 1; }; done
mkdir -p $O; [ -e $O/$T.vcf.gz ] && { echo "ERROR $O/$T.vcf.gz exists"; exit 1; }
[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $G) -ge 40000 ] || { echo "ERROR GPU $G has < 40,000 MiB free"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/pbdv.$SM.$H.$SRC.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
awk 'NF' $R > $W/ref.fa; $S faidx $W/ref.fa; cmp <(cut -f1,2 $R.fai) <(cut -f1,2 $W/ref.fa.fai) || { echo "ERROR the reference copy differs in names or lengths"; exit 1; }
awk -v p="$SM#$H#chr" -F'\t' 'index($1, p) == 1 {print $1 "\t0\t" $2}' $R.fai > $W/own.bed
log "start $T on $(hostname): GPU $G, cores $C, CRAM $(stat -c %s $B) bytes, $(wc -l < $W/own.bed) own contigs ($(awk '{s += $3} END {print s}' $W/own.bed) bp) of $(grep -c . $R.fai) sequences"
s=$(date +%s)
CUDA_VISIBLE_DEVICES=$G taskset -c $C apptainer exec --nv -B /moosefs,/scratch $SIF pbrun deepvariant --ref $W/ref.fa --in-bam $D/$B \
  --interval-file $W/own.bed --out-variants $W/$T.g.vcf --gvcf --num-gpus 1 --tmp-dir $W
log "Parabricks wall $(( $(date +%s) - s )) s"
for v in $T.vcf $T.g.vcf; do /usr/bin/bgzip -@ 4 $W/$v; /usr/bin/tabix -p vcf $W/$v.gz; for f in $v.gz $v.gz.tbi; do cp $W/$f $O/$f.part; [ "$(md5sum < $W/$f)" = "$(md5sum < $O/$f.part)" ] || { echo "ERROR md5 $O/$f"; exit 1; }; mv $O/$f.part $O/$f; done; done
log "records $(zcat $O/$T.vcf.gz | grep -vc '^#'), PASS $(zcat $O/$T.vcf.gz | awk -F'\t' '!/^#/ && $7 == "PASS"' | wc -l), hom-alt PASS $(zcat $O/$T.vcf.gz | awk -F'\t' '!/^#/ && $7 == "PASS" && $10 ~ /^1[\/|]1/' | wc -l), contigs $(zcat $O/$T.vcf.gz | grep -v '^#' | cut -f1 | sort -u | wc -l)"
log "DONE $T"
