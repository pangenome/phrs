#!/bin/bash
# GENECONV on all haplotypes (R1-M1 test 3a) as the published run (code.md "All haplotypes": duplicon_monophyly.py --msa-only
# --max-haps 1000 --max-haps-per-arm 1000, f8192 alignments, geneconv_families.py --batch-haps 20 --jobs 32; acrocentric with
# --max-cons-dist 0.05), on lambda01 with the script of final33_reruns/repo.
# MODE march = published windows (regression: alignments must match lambda01:/scratch/guarracino/tmp/phrs/m1c_all/msa);
# MODE final = the same with --exclude pggb_final33/remove33.txt.
# FAMILIES=pangenome in the environment: the 30 families of duplicon_families_pangenome.tsv (reference frame <= 4,000 bp, as in dup.sbatch) instead of the five.
# usage (lambda01): [FAMILIES=pangenome] nice -n 10 bash gcall_lambda.sh MODE OUTDIR
set -euxo pipefail
MODE=$1; OUT=$2; R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; PUB=/scratch/guarracino/tmp/phrs/m1c_all
GC=$HOME/tools/geneconv/1.81a-va_copy/geneconv; P=$R/repo/scripts/conversion
log () { echo "[$(date '+%F %T %Z')] $*"; }
EX=""; [ $MODE = final ] && EX="--exclude /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/remove33.txt"
[ $MODE = march ] || [ $MODE = final ] || { log "ERROR mode $MODE"; exit 2; }
[ ! -e $OUT ] || { log "ERROR $OUT exists, never overwrite"; exit 1; }
[ -s $P/geneconv_families.py ] || P=/moosefs/guarracino/HPRCv2/PHR_III/conversion/m1c_repo/scripts/conversion
log "host $(hostname), mode $MODE, exclude '$EX', FastGA md5 $(md5sum < $HOME/bin/fastga_erikg/FastGA | cut -c1-32), geneconv md5 $(md5sum < $GC | cut -c1-32), python $(python3 --version), scripts $R/repo + $P"
FAM=""; [ "${FAMILIES:-five}" = pangenome ] && FAM="--families-tsv scripts/cladistics/duplicon_families_pangenome.tsv --ref-max 4000"
W=/scratch/guarracino/tmp/gca$MODE${FAMILIES:-}; [ ! -e $W ] || { log "ERROR $W exists"; exit 1; }; mkdir -p $W/tmp
cd $R/repo
PATH=$HOME/bin/fastga_erikg:$PATH FASTGA=$HOME/bin/fastga_erikg/FastGA TMPDIR=$W/tmp python3 scripts/cladistics/duplicon_monophyly.py \
  $EX $FAM --workscratch $W/work --msa-dir $W/msa --msa-only --max-haps 1000 --max-haps-per-arm 1000 --out-json $W/m1c_all.json > $W/run.log 2>&1
log "alignments done: $(ls $W/msa/*_f8192_*.fa | wc -l) f8192 files"
if [ -n "$FAM" ]; then
  python3 $P/geneconv_families.py $W/msa/*_f8192_{units,arrays}.fa --geneconv $GC --out $W/gc_pangenome --batch-haps 20 --jobs 48 > $W/gc_pangenome.log 2>&1
  python3 $P/geneconv_summary.py $W/gc_pangenome > $W/summary.txt 2>&1; cat $W/summary.txt
  mkdir -p $OUT.part && cp -r $W/msa $W/gc_pangenome $W/*.log $W/summary.txt $W/m1c_all.json $OUT.part/ && mv $OUT.part $OUT; log "done: $OUT"; exit 0
fi
for f in $W/msa/*_f8192_*.fa; do b=$(basename $f); if cmp -s $f $PUB/msa/$b; then log "MSA $b IDENTICAL to published"; else log "MSA $b DIFFERENT from published ($(grep -c '>' $f) vs $(grep -c '>' $PUB/msa/$b) sequences)"; fi; done
python3 $P/geneconv_families.py $W/msa/TUBB8_TUBB8B_f8192_{units,arrays}.fa --geneconv $GC --out $W/gc_tubb8 --batch-haps 20 --jobs 32 > $W/gc_tubb8.log 2>&1
python3 $P/geneconv_families.py $W/msa/{D4Z4_DUX4L,OR4F,SEPTIN14}_f8192_{units,arrays}.fa --geneconv $GC --out $W/gc_rest --batch-haps 20 --jobs 32 > $W/gc_rest.log 2>&1
python3 $P/geneconv_families.py $W/msa/ACRO_P_REPEAT_f8192_{units,arrays}.fa --geneconv $GC --out $W/gc_acro --batch-haps 20 --jobs 32 --max-cons-dist 0.05 > $W/gc_acro.log 2>&1
python3 $P/geneconv_summary.py $W/gc_tubb8 $W/gc_rest $W/gc_acro > $W/summary.txt 2>&1
log "summary: $(wc -l < $W/summary.txt) lines"; cat $W/summary.txt
mkdir -p $OUT.part && cp -r $W/msa $W/gc_tubb8 $W/gc_rest $W/gc_acro $W/*.log $W/summary.txt $W/m1c_all.json $OUT.part/ && mv $OUT.part $OUT
log "done: $OUT"
