#!/bin/bash
#SBATCH -J flanksis
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Duplicon flank control scored per individual (flank_sister_control.py around the unchanged duplicon_monophyly.py), with the
# inputs, tools and arguments of the final-set duplicon run (final33_reruns/scripts/dup.sbatch final, dup_scipy/final).
# usage: sbatch -o LOG flank_sister_control.sbatch WRAPPER OUTDIR    (OUTDIR new)
set -euxo pipefail
WRAP=$1; OUT=$2; R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
export PYTHONPATH=/gnu/store/3kjr470qlch3hb5m6qddgid01fhk6cn8-python-numpy-1.26.4/lib/python3.11/site-packages:/gnu/store/rwrlbd05gb4ijrnvb7cwxl2biz5n75zb-python-scipy-1.12.0/lib/python3.11/site-packages
log () { echo "[$(date '+%F %T %Z')] $*"; }
[ ! -e $OUT ] || { log "ERROR $OUT exists, never overwrite"; exit 1; }
export PATH=$R/bin/fastga_erikg:/gnu/store/02z0lccy5klz70a7z2d5fdaaljp3w3jz-samtools-1.19/bin:$PATH FASTGA=$R/bin/fastga_erikg/FastGA
MOD=$R/repo/scripts/cladistics/duplicon_monophyly.py
free=$(df --output=avail -BG /scratch | tail -1 | tr -dc 0-9)
log "host $(hostname), wrapper $WRAP (md5 $(md5sum < $WRAP | cut -c1-32)), module $MOD (md5 $(md5sum < $MOD | cut -c1-32)), FastGA md5 $(md5sum < $FASTGA | cut -c1-32), /scratch free ${free} GB"
[ $free -ge 50 ] || { log "ERROR less than 50 GB free on /scratch"; exit 1; }
W=/scratch/guarracino/tmp/fs$SLURM_JOB_ID; mkdir -p $W/tmp $W/out
trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
cd $R/repo
t0=$(date +%s)
TMPDIR=$W/tmp $PY $WRAP $MOD $W/out/flank_sister -- --families-tsv scripts/cladistics/duplicon_families_pangenome.tsv --ref-max 4000 \
  --exclude /moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/remove33.txt --workscratch $W/work \
  --out-tsv $W/out/duplicon_monophyly.tsv --out-json $W/out/duplicon_monophyly_pangenome.json > $W/out/run.log 2>&1 \
  || { rc=$?; log "ERROR wrapper exit $rc"; tail -40 $W/out/run.log; mkdir -p $OUT.failed && cp $W/out/run.log $OUT.failed/; exit $rc; }
log "wrapper $(( $(date +%s) - t0 )) s; $(grep -E '^\[.*regime ' $W/out/run.log | tr '\n' ' ')"
mkdir -p $OUT.part && cp $W/out/flank_sister.tsv $W/out/flank_sister.json $W/out/duplicon_monophyly_pangenome.json $W/out/run.log $OUT.part/ && mv $OUT.part $OUT
log "done: $(ls $OUT | tr '\n' ' ')"
