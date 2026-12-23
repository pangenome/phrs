#!/bin/bash
#SBATCH -J pedimplant -c 32 --mem=100G -t 4:00:00 -p tux -x tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/logs/implant.%j.log
# usage: [ENDS=1 IDIR=implants_ends] sbatch direct_implant.sbatch TRANSMISSION LENGTH N SEED   (implant.py -> direct_scan.py -> direct_profile.py -> implant_eval.py)
set -euxo pipefail
export MM=/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2 TMPD=/scratch/guarracino/tmp/phrs/implant.$SLURM_JOB_ID; mkdir -p $TMPD
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; S=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/scripts; cd /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132; export QFA=$TMPD/implanted.fa OUTD=$TMPD
declare -A T=([pat]=PAN027pat_vs_PAN011 [mat]=PAN027mat_vs_PAN010 [kid]=PAN028mat_vs_PAN027)
$PY ${IMPLANT:-$S/implant.py} $1 $2 $3 $4 $QFA $TMPD/truth.tsv
$PY $S/direct_scan.py $1 $QFA inputs/${T[$1]}_joint.target.fa $TMPD $MM 32 $TMPD/$1.tsv
$PY $S/direct_profile.py $1 | grep -v "^RUN\|^short"
I=wholecmp/direct/${IDIR:-implants}; mkdir -p $I; cp $TMPD/truth.tsv $I/$1.$2.s$4.truth.tsv; cp $TMPD/$1.windows.tsv $I/$1.$2.s$4.windows.tsv
$PY $S/implant_eval.py $TMPD/truth.tsv $TMPD/$1.windows.tsv $2
rm -r /scratch/guarracino/tmp/phrs/implant.$SLURM_JOB_ID
