#!/bin/bash
# DeepVariant 1.10.0 (GPU container, WGS model) on one all-to-one short-read CRAM: illumina/cram/SM#H.SRC.cram against illumina/ref/SM#H.decoy.fa,
# calling only the haplotype's own contigs (SM#H#chr*, not the decoys chrM, EBV, other-haplotype sex chromosome). Q100 (Hansen et al. 2026) step
# "small errors from short-read homozygous calls": the hom-alt calls are candidate corrections. VCF + gVCF (gVCF for the later DeepTrio/GLnexus step).
# usage: bash dv_short.sh SM H SRC GPU SHARDS CORES [CONTIG]   (lambda01; CONTIG = one contig only, for a timing test; out dir then illumina/dv_test)
# out: illumina/dv[_test]/SM#H.SRC[.CONTIG].{vcf.gz,g.vcf.gz}(+.tbi), .runtime.txt; scratch /scratch/$USER/tmp/phrs/dv.*
set -euxo pipefail
SM=$1; H=$2; SRC=$3; G=$4; N=$5; C=$6; ONE=${7:-}; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
R=illumina/ref/$SM#$H.decoy.fa; B=illumina/cram/$SM#$H.$SRC.cram; SIF=containers/deepvariant_1.10.0-gpu.sif
log () { echo "[$(date -Is)] $*"; }; for f in $R $R.fai $B $B.crai $SIF; do [ -s $f ] || { echo "ERROR missing $f"; exit 1; }; done
if [ -n "$ONE" ]; then O=illumina/dv_test; T=$SM#$H.$SRC.$ONE; REG=$ONE; else O=illumina/dv; T=$SM#$H.$SRC; REG=$(cut -f1 $R.fai | grep "^$SM#$H#chr" | tr '\n' ' '); fi
mkdir -p $O; [ -e $O/$T.vcf.gz ] && { echo "ERROR $O/$T.vcf.gz exists"; exit 1; }
[ $(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i $G) -ge 20000 ] || { echo "ERROR GPU $G has < 20,000 MiB free"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/dv.$SM.$H.$SRC.XXXX)
log "start $SM hap$H $SRC on $(hostname): GPU $G, $N shards on cores $C, regions: $(echo $REG | wc -w) contigs, $(cut -f1 $R.fai | grep -c .) in the reference, scratch $W, out $O/$T"
log "CRAM $B: $(stat -c %s $B) bytes; GPU $G before: $(nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader -i $G)"
CUDA_VISIBLE_DEVICES=$G taskset -c $C apptainer exec --nv -B /moosefs,/scratch $SIF /opt/deepvariant/bin/run_deepvariant \
  --model_type WGS --ref $D/$R --reads $D/$B --regions "$REG" --num_shards $N \
  --output_vcf $W/$T.vcf.gz --output_gvcf $W/$T.g.vcf.gz --intermediate_results_dir $W/tmp --logging_dir $W/logs --runtime_report
ls -la $W; for f in $T.vcf.gz $T.vcf.gz.tbi $T.g.vcf.gz $T.g.vcf.gz.tbi; do cp $W/$f $O/$f.part; cmp $W/$f $O/$f.part; mv $O/$f.part $O/$f; done
cp $W/logs/*runtime*.tsv $O/$T.runtime.tsv 2>/dev/null || ls $W/logs
log "records: $(zcat $O/$T.vcf.gz | grep -vc '^#'), PASS $(zcat $O/$T.vcf.gz | awk -F'\t' '!/^#/ && $7 == "PASS"' | wc -l), hom-alt PASS $(zcat $O/$T.vcf.gz | awk -F'\t' '!/^#/ && $7 == "PASS" && $10 ~ /^1\/1/' | wc -l)"
du -sh $W; log "DONE $T"; rm -r $W
