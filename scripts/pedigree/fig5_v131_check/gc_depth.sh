#!/bin/bash
# Depth by GC class, Element cell vs Illumina cell (user 2026-12-11 "verifica": is the lower Element-only QV a GC coverage dropout?).
# 1 kb windows on every contig of HAP (v1.3.1 coordinates, illumina/ref/HAP.decoy.fa, the reference of the CRAMs), GC from that FASTA,
# mean depth per window from samtools bedcov (default filters: no unmapped, secondary, QC-fail, duplicate reads) for
# illumina/cram/HAP.{illumina_cell,element_cell}.cram, one job per contig and source. Summary by gc_depth.py.
# usage: gc_depth.sh HAP CORES JOBS   out: /scratch/guarracino/tmp/phrs/gc_depth/HAP.{windows,depth.SRC}.tsv
set -euxo pipefail
H=$1; C=$2; J=$3; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; G=/gnu/store
S=$G/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BT=$G/18fiwlwr3d3jglkcypdv5250d098ax12-bedtools-2.31.1/bin/bedtools
R=illumina/ref/$H.decoy.fa; O=/scratch/guarracino/tmp/phrs/gc_depth; mkdir -p $O/parts; log(){ echo "[$(date -Is)] $*"; }
log "start $H, cores $C, $J jobs, ref $R"
awk -v h="$H#" 'index($1, h) == 1' $R.fai | cut -f1,2 > $O/$H.genome
$BT makewindows -g $O/$H.genome -w 1000 | taskset -c $C $BT nuc -fi $R -bed - | awk 'NR > 1 {print $1 "\t" $2 "\t" $3 "\t" $5 "\t" $10}' > $O/$H.windows.tsv
log "windows: $(wc -l < $O/$H.windows.tsv) on $(wc -l < $O/$H.genome) contigs (columns chrom start end GC_fraction N_count)"
for src in illumina_cell element_cell; do for c in $(cut -f1 $O/$H.genome); do echo "$src $c"; done; done | \
  taskset -c $C xargs -P $J -n 2 sh -c 'awk -v c="$1" "\$1 == c" '$O/$H'.windows.tsv | cut -f1-3 > '$O'/parts/$0.$1.bed && '$S' bedcov --reference '$R' '$O'/parts/$0.$1.bed illumina/cram/'$H'.$0.cram > '$O'/parts/$0.$1.cov'
for src in illumina_cell element_cell; do
  for c in $(cut -f1 $O/$H.genome); do cat $O/parts/$src.$c.cov; done > $O/$H.depth.$src.tsv
  log "$src: $(wc -l < $O/$H.depth.$src.tsv) windows with depth"
  [ $(wc -l < $O/$H.depth.$src.tsv) -eq $(wc -l < $O/$H.windows.tsv) ] || { log "ERROR $src window count differs"; exit 1; }
done
rm -r $O/parts; log "DONE $H"
