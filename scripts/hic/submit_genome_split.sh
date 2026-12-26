#!/bin/bash
# Certain contacts of the four human maps and of the simulated true contacts against the whole genome, homologs as one sequence, with the best other place of every monomer. Outputs OUT/NAME.wgh.tsv
set -euxo pipefail
X=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33; R=$X/realdist; C=$R/contact_reads; D=$X/certain/review/data; DIR=$R/scripts19; OUT=$R/genome_split; H=/moosefs/guarracino/HPRCv2/PHR_III/HiC; mkdir -p $OUT; cd $R/logs
row () { printf '%s\t%s\t%s\t%s\t%s\n' "$@"; }; list () { tr ',' '\n' < $1 | grep . | paste -sd,; }
{ row hg002 porec $D/porec.hom.tsv.gz $(list $D/porec.reads.txt) 0; row hg002 cifi $D/cifi.hom.tsv.gz $(list $D/cifi.reads.txt) 0; row hg002 hg002hic $D/hic.hom.tsv.gz $(list $D/hic.reads.txt) 0; row chm13 chm13 $C/chm13.wg.tsv $(list $D/chm13.reads.txt) 0
  row hg002 ptrue127 $D/p127.hom.tsv.gz $C/ptrue127.tsv.gz 0; row hg002 ptrue128 $D/p128.hom.tsv.gz $C/ptrue128.tsv.gz 0; row hg002 true116 $D/cifitrue.hom.tsv.gz $C/true116.tsv.gz 25000; row hg002 hg002hictrue36 $D/hictrue.hom.tsv.gz $C/hg002hictrue36.tsv.gz 0; row chm13 chm13true36 $C/chm13true36.wg.tsv $C/chm13true36.tsv.gz 0; } > $OUT/sets.tsv
S=$DIR/contact_genome_split.sbatch; L=$R/logs/%x.%A_%a.log
p=$(sbatch --parsable -c 4 --mem=40G -t 1:00:00 -J rs_gs_prep -o $R/logs/%x.%j.log $S prep $DIR $OUT/sets.tsv $OUT)
a=$(sbatch --parsable -d afterok:$p -c 8 --mem=16G -t 4:00:00 -a 0-35%14 -J rs_gs_hg002 -o $L $S edits $DIR hg002 $OUT 36 $H/HG002/HG002.fa.gz $X/hg002_null.ext.fa.gz)
b=$(sbatch --parsable -d afterok:$p -c 8 --mem=16G -t 4:00:00 -a 0-7%4 -J rs_gs_chm13 -o $L $S edits $DIR chm13 $OUT 8 $H/CHM13/CHM13.fa.gz $X/chm13_null.ext.fa.gz)
sbatch -d afterok:$a:$b -c 4 --mem=40G -t 1:00:00 -J rs_gs_join -o $R/logs/%x.%j.log $S join $DIR $OUT/sets.tsv $OUT hg002 36 chm13 8
