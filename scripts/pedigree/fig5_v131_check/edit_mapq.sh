#!/bin/bash
# Fraction of Element short-read bases with MAPQ >= 20 around each v1.3.2 edit (paralog flag, meeting 2026-12-08).
# usage: edit_mapq.sh HAP CORES   in: v132_work/short/HAP.edits.vcf.gz, illumina/cram/HAP.element_cell.cram; out: v132_work/mapq/HAP.tsv
# WD: root dir (default washu_v131, run_v132.sh check copies use another).
# columns: contig, start0, end (edit REF span +- 50 bp), source, bases_all (MAPQ >= 0), bases_q20 (MAPQ >= 20); duplicated = bases_q20 < 0.9 * bases_all
set -euxo pipefail
H=$1; C=$2; D=${WD:-/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131}; cd $D; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
O=v132_work/mapq; mkdir -p $O; W=$(mktemp -d /scratch/$USER/tmp/phrs/emq.XXXX); trap 'rm -rf $W' EXIT
zcat v132_work/short/$H.edits.vcf.gz | awk -F'\t' '!/^#/ {s=$2-1-50; if (s<0) s=0; split($8,a,"SRC="); print $1"\t"s"\t"$2-1+length($4)+50"\t"a[2]}' > $W/e.bed
echo "[$(date -Is)] $H $(wc -l < $W/e.bed) edits"
taskset -c $C $S bedcov -Q 0 -j --reference illumina/ref/$H.decoy.fa $W/e.bed illumina/cram/$H.element_cell.cram > $W/a.tsv
taskset -c $C $S bedcov -Q 20 -j --reference illumina/ref/$H.decoy.fa $W/e.bed illumina/cram/$H.element_cell.cram > $W/q.tsv
paste $W/a.tsv <(cut -f5 $W/q.tsv) > $O/$H.tsv
[ $(wc -l < $O/$H.tsv) -eq $(wc -l < $W/e.bed) ] || { echo "ERROR row count"; exit 1; }
awk -F'\t' '{d=($6<0.9*$5)?"dup":"unique"; n[$4" "d]++} END{for(k in n) print k, n[k]}' $O/$H.tsv | sort
echo "[$(date -Is)] DONE $H"
