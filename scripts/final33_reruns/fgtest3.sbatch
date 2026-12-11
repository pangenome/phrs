#!/bin/bash
#SBATCH -J fgtest3
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Why does FastGA segfault (-11) on DDX11L inside dup.sbatch (2986507/13 tux08, 2988634/5 tux06) but not in fgtest2
# (2987081 tux06, 2987082 octopus02)? Build the inputs exactly as dup.sbatch (same W path layout, TMPDIR, GNU time),
# keep them, then call FastGA directly on them varying one factor at a time.
set -uxo pipefail
R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; B=$R/bin/fastga_erikg
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
export PYTHONPATH=/gnu/store/3kjr470qlch3hb5m6qddgid01fhk6cn8-python-numpy-1.26.4/lib/python3.11/site-packages
TIME=/gnu/store/jfl4r41flscb35k79dglqma7faqnzs70-time-1.9/bin/time
export PATH=$B:/gnu/store/02z0lccy5klz70a7z2d5fdaaljp3w3jz-samtools-1.19/bin:$PATH FASTGA=$B/FastGA
echo "host $(hostname) $(date) FastGA md5 $(md5sum < $B/FastGA | cut -c1-32)"
W=/scratch/guarracino/tmp/final33_reruns/dup.march.$SLURM_JOB_ID; S=/scratch/guarracino/tmp/fg3.$SLURM_JOB_ID
mkdir -p $W/tmp $W/out $S/tmp; trap 'rm -rf $W $S' EXIT
cd $R/repo
echo "== A: dup.sbatch command as is"
TMPDIR=$W/tmp $TIME -v $PY scripts/cladistics/duplicon_monophyly.py --families-tsv scripts/cladistics/duplicon_families_pangenome.tsv --ref-max 4000 \
  --only-family DDX11L --workscratch $W/work --msa-dir $W/out/msa --out-tsv $W/out/o.tsv --out-json $W/out/o.json > $S/A.log 2>&1; echo "A rc $?"; grep -E "FATAL|ran \(" $S/A.log | tail -3 | cut -c1-200
echo "== B: same without GNU time"
rm -rf $W/work $W/out/*; TMPDIR=$W/tmp $PY scripts/cladistics/duplicon_monophyly.py --families-tsv scripts/cladistics/duplicon_families_pangenome.tsv --ref-max 4000 \
  --only-family DDX11L --workscratch $W/work --msa-dir $W/out/msa --out-tsv $W/out/o.tsv --out-json $W/out/o.json > $S/B.log 2>&1; echo "B rc $?"; grep -E "FATAL" $S/B.log | head -2 | cut -c1-200
echo "== C: same without --msa-dir"
rm -rf $W/work $W/out/*; TMPDIR=$W/tmp $PY scripts/cladistics/duplicon_monophyly.py --families-tsv scripts/cladistics/duplicon_families_pangenome.tsv --ref-max 4000 \
  --only-family DDX11L --workscratch $W/work --out-tsv $W/out/o.tsv --out-json $W/out/o.json > $S/C.log 2>&1; echo "C rc $?"; grep -E "FATAL" $S/C.log | head -2 | cut -c1-200
ls -la $W/work | head -12
Q=$W/work/query_DDX11L.fa; T=$W/work/target_DDX11L.fa
[ -s $Q ] || { echo "ERROR no query file"; exit 1; }
md5sum $Q $T
for v in "TMPDIR=$W/tmp -T32" "TMPDIR=$S/tmp -T32" "TMPDIR=$W/tmp -T16" "TMPDIR=$W/tmp -T8"; do
  td=${v%% *}; th=${v##* }
  env $td $B/FastGA -pafS -l500 -i0.7 -f512 $th $Q $T > $S/x.paf 2> $S/x.err; rc=$?
  echo "direct $v: rc $rc, $(wc -l < $S/x.paf) records; stderr: $(head -c 300 $S/x.err)"
done
cp $Q $T $S/; for th in -T32 -T8; do env TMPDIR=$S/tmp $B/FastGA -pafS -l500 -i0.7 -f512 $th $S/query_DDX11L.fa $S/target_DDX11L.fa > $S/y.paf 2> $S/y.err; echo "short input paths $th: rc $?, $(wc -l < $S/y.paf) records; stderr: $(head -c 300 $S/y.err)"; done
echo "path lengths: W/work $(echo -n $W/work | wc -c), S $(echo -n $S | wc -c)"
echo "end $(date)"
