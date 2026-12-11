#!/bin/bash
# Build paf_F001_fixed and paf_rev_F001_fixed (symlinks to the originals, with the PAFs redone by
# flank5mb_wfmash_split_checked.sbatch in paf_F001_redo / paf_rev_F001_redo in place of the damaged ones), then submit the
# 5 Mb PHR call of job 2973090 on them twice: impg f773342 (reduced_call.sbatch) and impg 2c123bf (reduced_call_impg2c123bf.sbatch).
# usage: bash build_fixed_and_call.sh
set -euxo pipefail
S=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb; cd $S
for d in paf_F001 paf_rev_F001; do
  [ ! -e ${d}_fixed ] || { echo "ERROR ${d}_fixed exists"; exit 1; }
  mkdir ${d}_fixed; n=0; r=0
  for f in $d/*.paf.gz; do b=$(basename $f)
    if [ -e ${d}_redo/$b ]; then ln -s $S/${d}_redo/$b ${d}_fixed/$b; r=$((r + 1)); else ln -s $S/$f ${d}_fixed/$b; fi; n=$((n + 1)); done
  [ $r -eq $(ls ${d}_redo/*.paf.gz | wc -l) ] || { echo "ERROR not every redone PAF of ${d}_redo has an original"; exit 1; }
  echo "$d: linked $n PAFs, $r from ${d}_redo"
done
A="--own-dir $S/paf_F001_fixed --rev-dir $S/paf_rev_F001_fixed --keep $S/sat5mb.queries.txt --targets $S/sat5mb.targets.txt --fai /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/hprcv2.telo_5Mb_trimmed.clean28.fa.gz.fai --max 5000000"
sbatch --parsable -J sat5f773 -o $S/logs/fixed_f773342.%j.log $S/reduced_call.sbatch $A --out $S/F001fixed.f773342.sat1110
sbatch --parsable -J sat5i2c1 -o $S/logs/fixed_2c123bf.%j.log $S/reduced_call_impg2c123bf.sbatch $A --out $S/F001fixed.2c123bf.sat1110
