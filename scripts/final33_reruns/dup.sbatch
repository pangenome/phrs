#!/bin/bash
#SBATCH -J f33dup
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Duplicon copy trees (duplicon_monophyly.py, 30 pangenome families, 4 kb references) as the published run
# (code.md: --families-tsv duplicon_families_pangenome.tsv --ref-max 4000 --msa-dir, FastGA of lambda01:~/bin/fastga_erikg,
# md5 ed1f056ce13e1ae395692342891e6de3). REPO = $R/repo: data/ and slides/ link to conversion/m1c_repo, as the published run.
# MODE march = published sampling (regression); final = the same with --exclude pggb_final33/remove33.txt. FAMILIES=five in the environment: the five
# families built in the script, with its default reference length (the run behind ACRO_P_REPEAT of Fig. 4d and ED5, scripts/cladistics/duplicon_monophyly.json).
# usage: sbatch -o LOG dup.sbatch MODE OUTDIR
set -euxo pipefail
MODE=$1; OUT=$2; R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
export PYTHONPATH=/gnu/store/3kjr470qlch3hb5m6qddgid01fhk6cn8-python-numpy-1.26.4/lib/python3.11/site-packages:/gnu/store/rwrlbd05gb4ijrnvb7cwxl2biz5n75zb-python-scipy-1.12.0/lib/python3.11/site-packages
TIME=/gnu/store/jfl4r41flscb35k79dglqma7faqnzs70-time-1.9/bin/time
log () { echo "[$(date '+%F %T %Z')] $*"; }
EX=""; [ $MODE = final ] && EX="--exclude /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/remove33.txt"
[ $MODE = march ] || [ $MODE = final ] || { log "ERROR mode $MODE"; exit 2; }
FAM="--families-tsv scripts/cladistics/duplicon_families_pangenome.tsv --ref-max 4000"; [ "${FAMILIES:-pangenome}" = five ] && FAM=""
[ ! -e $OUT ] || { log "ERROR $OUT exists, never overwrite"; exit 1; }
export PATH=$R/bin/fastga_erikg:/gnu/store/02z0lccy5klz70a7z2d5fdaaljp3w3jz-samtools-1.19/bin:$PATH FASTGA=$R/bin/fastga_erikg/FastGA
free=$(df --output=avail -BG /scratch | tail -1 | tr -dc 0-9)
$PY -c 'import numpy, scipy.cluster.hierarchy' || { log "ERROR numpy/scipy import failed"; exit 1; }
log "host $(hostname), mode $MODE, exclude '${EX}', families '${FAM:-five built in}', FastGA md5 $(md5sum < $FASTGA | cut -c1-32), $(samtools --version | head -1), python $($PY --version), numpy $($PY -c 'import numpy; print(numpy.__version__)'), /scratch free ${free} GB"
[ $free -ge 50 ] || { log "ERROR less than 50 GB free on /scratch"; exit 1; }
# Short work path: FastGA (md5 ed1f056c...) segfaults (-11) when TMPDIR is /scratch/guarracino/tmp/final33_reruns/dup.march.<id>/tmp
# and runs with /scratch/guarracino/tmp/fg3.<id>/tmp on the same inputs, node and threads (test/fgtest3.tux08.2991365.log).
W=/scratch/guarracino/tmp/dup$SLURM_JOB_ID; mkdir -p $W/tmp $W/out
trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
cd $R/repo
t0=$(date +%s)
TMPDIR=$W/tmp $TIME -v $PY scripts/cladistics/duplicon_monophyly.py $FAM \
  $EX --workscratch $W/work --msa-dir $W/out/msa --out-tsv $W/out/duplicon_monophyly.tsv --out-json $W/out/duplicon_monophyly_pangenome.json > $R/logs/dup.$MODE.$SLURM_JOB_ID.run.log 2>&1 || { rc=$?; log "ERROR duplicon_monophyly.py exit $rc, last lines:"; tail -40 $R/logs/dup.$MODE.$SLURM_JOB_ID.run.log; exit $rc; }
cp $R/logs/dup.$MODE.$SLURM_JOB_ID.run.log $W/out/run.log
nerr=$($PY -c 'import json,sys; d=json.load(open(sys.argv[1])); print(sum(1 for f in d["families"].values() if "error" in f))' $W/out/duplicon_monophyly_pangenome.json)
[ "$nerr" -eq 0 ] || { log "ERROR $nerr families with an error in the JSON"; grep -m5 -i "error" $W/out/run.log; exit 1; }
log "duplicon_monophyly.py $(( $(date +%s) - t0 )) s; $(awk '/FAILED/ {n++} END {print n + 0}' $W/out/run.log) failed families; $(grep 'Maximum resident' $W/out/run.log)"
mkdir -p $OUT.part && cp -r $W/out/* $OUT.part/ && mv $OUT.part $OUT
log "done: $(ls $OUT | tr '\n' ' ')"
