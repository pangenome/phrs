#!/bin/bash
#SBATCH -J maskphrfa
#SBATCH -p allnodes
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 12:00:00
# R1-M8 communities after repeat masking: hard-mask (N) the repeat classes CLASSES of the mask TSV in the 500 kb flanks
# (bedtools maskfasta), then extract the PHRs of CALLS from the masked flanks with extract_phr_fasta.sbatch (same names as the
# unmasked PHR FASTA). mash skips k-mers that contain N (checked: mash_n_test.sh), so the mash communities of the output use only
# unmasked sequence. Logs the masked bp (merged mask vs N added).
# usage: sbatch masked_phr_fasta.sbatch FLANKS_FA_GZ MASK_TSV_GZ CLASSES(comma) CALLS_TSV EXTRACT_SBATCH OUT_FA (OUT_FA.gz must not exist)
set -euxo pipefail
FA=$1; M=$2; CL=$3; CALLS=$4; EX=$5; OUT=$6
[ -e "$OUT.gz" ] && { echo "ERROR $OUT.gz exists"; exit 1; }
export PATH=/gnu/store/zh9z8jjj2kwh9ndls14ccr9kh6n8hk0x-bedtools-2.31.1/bin:$PATH
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
W=/scratch/guarracino/tmp/phrs/maskphrfa.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT
log () { echo "[$(date -Is)] $*"; }
log "host $(hostname); flanks $FA; mask $M; classes $CL; calls $CALLS; out $OUT"
zcat $FA > $W/flanks.fa
zcat $M | awk -F'\t' -v c=",$CL," 'index(c, "," $4 ",") {print $1 "\t" $2 "\t" $3}' | sort -k1,1 -k2,2n | bedtools merge -i - > $W/mask.bed
log "mask rows kept and merged: $(wc -l < $W/mask.bed) intervals, $(awk '{s += $3 - $2} END {print s}' $W/mask.bed) bp"
n0=$(grep -v '^>' $W/flanks.fa | tr -cd 'Nn' | wc -c)
bedtools maskfasta -fi $W/flanks.fa -bed $W/mask.bed -fo $W/flanks.masked.fa
n1=$(grep -v '^>' $W/flanks.masked.fa | tr -cd 'Nn' | wc -c)
log "N in flanks before $n0, after $n1, added $((n1 - n0))"
$BGZ -@ 8 -l 6 $W/flanks.masked.fa; $S faidx $W/flanks.masked.fa.gz
cmp <(cut -f1,2 $W/flanks.masked.fa.gz.fai) <(cut -f1,2 $FA.fai) || { echo "ERROR masked flanks differ in names or lengths from $FA"; exit 1; }
log "masked flanks: same names and lengths as $FA"
bash $EX --calls $CALLS --flanks $W/flanks.masked.fa.gz --out $OUT
$S faidx $OUT.gz
log "PHR FASTA $OUT.gz: $(wc -l < $OUT.gz.fai) sequences, $(awk '{s += $2} END {print s}' $OUT.gz.fai) bp"
