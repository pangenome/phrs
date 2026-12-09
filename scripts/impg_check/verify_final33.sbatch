#!/bin/bash
#SBATCH -p tux,1tbmem,highmem -c 48 --mem 400G -t 1-00:00:00 --exclude octopus05,octopus06,octopus07
# README.md step 2: rebuild the impg index of the published final 500 kb PHR call (job 2927016, w500final33.f773342) exactly as
# flank5mb_phr_call.sbatch did (18,794 target PAFs of xpF/pafset_allF001 filtered to queries in keep18794, bgzip 1.19,
# find | sort list, impg f773342 index -t 48) and verify every index entry with impg_index_verify.
# The index of 2927016 itself was deleted by its EXIT trap, so this checks a rebuilt index.
# Usage: sbatch -o OUT/verify_final33.%j.log verify_final33.sbatch OUT VERIFY_BIN
set -euxo pipefail
O=${1:?out dir}; V=${2:?verifier}
P=/moosefs/guarracino/HPRCv2/PHR_III; PD=$P/flank5mb/xpF/pafset_allF001; PFX=hprcv2.1Mb.telo_500kb_trimmed.all-vs-; KEEP=$P/pggb_final33/keep18794.txt
IMPG=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg; N=48
BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
log () { echo "[$(date -Is)] $*"; }
W=$(mktemp -d /scratch/guarracino/tmp/phrs/vfin.XXXX); mkdir $W/paf; log "work $W on $(hostname), $(df -h $W | tail -1)"
python3 -c 'import sys; [print(sys.argv[2] + "/" + sys.argv[3] + l.strip().translate(str.maketrans(":@#-", "____")) + ".paf.gz") for l in open(sys.argv[1]) if l.strip()]' $KEEP $PD "$PFX" > $W/sel.txt
while read f; do [ -s $f ] || { echo "ERROR missing PAF $f"; exit 1; }; done < $W/sel.txt
export KEEP BGZ W
xargs -P $N -I{} bash -c 'set -eo pipefail; zcat {} | awk -F"\t" "NR == FNR {k[\$1]; next} \$1 in k" $KEEP - | $BGZ > $W/paf/$(basename {})' < $W/sel.txt
log "filtered $(ls $W/paf | wc -l) PAFs, $(du -sh $W/paf | cut -f1) (2927016: 18794 PAFs, 97G)"
find $W/paf -name "*.paf.gz" | sort > $W/paf.list
t0=$(date +%s); $IMPG index --alignment-list $W/paf.list -i $W/idx.impg -t $N; log "impg index $(du -sh $W/idx.impg | cut -f1), $(( $(date +%s) - t0 )) s (2927016: 32G)"
$V $W/idx.impg $W/paf.list $O/vfin33 $N
log done
