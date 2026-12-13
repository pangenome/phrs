#!/bin/bash
# Parabricks 4.7.1 deepvariant on long reads aligned to the whole diploid assembly ("all-to-all", Q100 rounds 1-3): HiFi blood in pacbio mode,
# ONT duplex (R10) in ont mode. Reference: scratch copy of longref/SM.dip.fa without empty lines, names and lengths checked.
# usage: bash pb_dv_long.sh SM TYPE GPU CORES [CHR]   TYPE = hifi_blood | ont_duplex; CHR (e.g. chr20) limits the run to SM#1#CHR and SM#2#CHR (timing test)
# out: longdv/SM.TYPE.pb.vcf.gz(+.tbi) or longdv_test/SM.TYPE.CHR.pb.vcf.gz, md5 read back
set -euxo pipefail
SM=$1; TY=$2; G=$3; C=$4; CH=${5:-}; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
case $TY in hifi_blood) MODE=pacbio;; ont_duplex) MODE=ont;; *) echo "ERROR unknown TYPE $TY"; exit 1;; esac
R=longref/$SM.dip.fa; B=longmap/$SM.$TY.cram; SIF=containers/parabricks_4.7.1-1.sif; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
if [ -n "$CH" ]; then O=longdv_test; T=$SM.$TY.$CH.pb; else O=longdv; T=$SM.$TY.pb; fi
log () { echo "[$(date -Is)] $*"; }; for f in $R $R.fai $B $B.crai $SIF; do [ -s $f ] || { echo "ERROR missing $f"; exit 1; }; done
mkdir -p $O; [ -e $O/$T.vcf.gz ] && { echo "ERROR $O/$T.vcf.gz exists"; exit 1; }
[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $G) -ge 40000 ] || { echo "ERROR GPU $G has < 40,000 MiB free"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/pbdvl.$SM.$TY.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
awk 'NF' $R > $W/ref.fa; $S faidx $W/ref.fa; cmp <(cut -f1,2 $R.fai) <(cut -f1,2 $W/ref.fa.fai) || { echo "ERROR the reference copy differs in names or lengths"; exit 1; }
if [ -n "$CH" ]; then awk -v a="$SM#1#$CH" -v b="$SM#2#$CH" -F'\t' '$1 == a || $1 == b {print $1 "\t0\t" $2}' $R.fai > $W/reg.bed; else awk -F'\t' '{print $1 "\t0\t" $2}' $R.fai > $W/reg.bed; fi
[ -s $W/reg.bed ] || { echo "ERROR no region for $CH"; exit 1; }
log "start $T on $(hostname): mode $MODE, GPU $G, cores $C, CRAM $(stat -c %s $B) bytes, $(wc -l < $W/reg.bed) contigs ($(awk '{s += $3} END {print s}' $W/reg.bed) bp)"
s=$(date +%s)
CUDA_VISIBLE_DEVICES=$G taskset -c $C apptainer exec --nv -B /moosefs,/scratch $SIF pbrun deepvariant --mode $MODE --ref $W/ref.fa --in-bam $D/$B \
  --interval-file $W/reg.bed --out-variants $W/$T.vcf --num-gpus 1 --tmp-dir $W
log "Parabricks wall $(( $(date +%s) - s )) s"
/usr/bin/bgzip -@ 4 $W/$T.vcf; /usr/bin/tabix -p vcf $W/$T.vcf.gz
for f in $T.vcf.gz $T.vcf.gz.tbi; do cp $W/$f $O/$f.part; [ "$(md5sum < $W/$f)" = "$(md5sum < $O/$f.part)" ] || { echo "ERROR md5 $O/$f"; exit 1; }; mv $O/$f.part $O/$f; done
log "records $(zcat $O/$T.vcf.gz | grep -vc '^#'), PASS $(zcat $O/$T.vcf.gz | awk -F'\t' '!/^#/ && $7 == "PASS"' | wc -l), hom-alt PASS $(zcat $O/$T.vcf.gz | awk -F'\t' '!/^#/ && $7 == "PASS" && $10 ~ /^1[\/|]1/' | wc -l), contigs $(zcat $O/$T.vcf.gz | grep -v '^#' | cut -f1 | sort -u | wc -l)"
log "DONE $T"
