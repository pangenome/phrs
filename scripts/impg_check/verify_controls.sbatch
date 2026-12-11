#!/bin/bash
#SBATCH -p workers,highmem,1tbmem -c 8 --mem 32G -t 2:00:00 --exclude octopus05,octopus06,octopus07
# Controls for impg_index_verify (README.md): negative = the HG02391 chr14_parm -F 0.01 PAF indexed alone with impg f773342,
# verified with its own list (expect 0 bad); positive = that PAF + HG00097#1 chr21_parm indexed as [A, B] and verified with
# the list reversed [B, A] (the e2621af defect: every entry names the other file; expect bad entries), and with [A, B] (expect 0).
# Usage: sbatch -o OUT/verify_controls.%j.log verify_controls.sbatch OUT VERIFY_BIN
set -euxo pipefail
O=${1:?out dir}; V=${2:?verifier}
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb
IMPG=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
A=$D/paf_F001/HG02391_2_JBHDXK010000043.1_16519_5016518_chr14_parm.paf.gz
B=$D/paf_F001/HG00097_1_CM094072.1_4314_5004313_chr21_parm.paf.gz
W=$(mktemp -d /scratch/guarracino/tmp/phrs/vctl.XXXX); echo "work $W on $(hostname)"
for f in $A $B; do zcat $f | awk -F'\t' 'NR == FNR {k[$1]; next} $1 in k' $D/sat5mb.queries.txt - | $BGZ > $W/$(basename $f); done
echo $W/$(basename $A) > $W/a.list; printf '%s\n%s\n' $W/$(basename $A) $W/$(basename $B) > $W/ab.list; tac $W/ab.list > $W/ba.list
$IMPG index --alignment-list $W/a.list -i $W/a.impg -t 8
$IMPG index --alignment-list $W/ab.list -i $W/ab.impg -t 8
$V $W/a.impg $W/a.list $O/vctl.neg 8
$V $W/ab.impg $W/ab.list $O/vctl.ab 8
$V $W/ab.impg $W/ba.list $O/vctl.ba 8
echo "$(date) done"
