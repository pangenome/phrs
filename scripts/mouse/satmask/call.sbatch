#!/bin/bash
#SBATCH -J satmask_call
#SBATCH -p allnodes
#SBATCH -c 24
#SBATCH --mem=96G
#SBATCH -t 24:00:00
#SBATCH -w octopus02
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/logs/%x.%j.log
# Mouse 1 Mb PHR call -> PHR FASTA -> pggb -> odgi similarity -> arm-level distance matrix, with the commands and parameters of
# /moosefs/guarracino/HPRCv2/scripts/mouse_pipeline/run_mouse_1Mb_pipeline.sh steps 3-8 (job 1691805, 2026-03-27), on a given
# trimmed-flank FASTA. Differences from the original, all logged: impg is f773342 (the original binary no longer exists), the
# gfaffix is the guix gfaffix 0.2.1 (same version as the original, whose /moosefs GFAffix build no longer exists), samtools 1.19 and htslib 1.19 from the guix store (compute nodes have none), the
# caller is the paper version scripts/phr-detection/find-multichr-regions-incremental.py, threads 24 instead of 48 for wfmash, impg and odgi, and all work is
# in node /scratch. GNU time 1.9 from the store is on PATH: pggb runs timer=$(which time) under set -e and octopus02 has no /usr/bin/time
# (job 2979401 died there with no message, 2026-12-09). Run once on the original flanks (control, must reproduce the published PHR table) and once on the masked flanks.
# usage: sbatch call.sbatch FLANKS_FA_GZ OUTDIR CALLER
set -euxo pipefail
# Step 8 runs R from an existing /gnu/store profile (no guix daemon), set in satmask_env.sh.
F=$1; O=$2; CALLER=$3; T=${T:-24}
date; hostname; echo "flanks $F out $O caller $CALLER"
[ -e $O/mouse.dist_matrix.tsv ] && { echo "ERROR $O already has a result"; exit 1; }
mkdir -p $O
DB=/moosefs/guarracino/HPRCv2; . $DB/PHR_III/mouse_T2T/satmask/bin/satmask_env.sh
WFMASH=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash
IMPG=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg
export PATH="/gnu/store/jfl4r41flscb35k79dglqma7faqnzs70-time-1.9/bin:/gnu/store/4yjldswcvgyna7hzpiqdlr7q5ll50c4m-gfaffix-0.2.1/bin:/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/5xl62kic8mrb9p0sdwzf1wrf1cb0ar0y-htslib-1.19/bin:/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin:/moosefs/guarracino/pggb_wfmash023/seqwish/bin:/moosefs/guarracino/pggb_wfmash023/smoothxg/bin:/moosefs/guarracino/tools_for_genotyping/GFAffix/target/release:/moosefs/guarracino/pggb_wfmash023/smoothxg/deps/odgi/bin:/moosefs/guarracino/pggb_wfmash023/pggb:$PATH"
$WFMASH --version; $IMPG --version; odgi version; which pggb seqwish smoothxg gfaffix samtools bgzip time pigz; $(which time) --version  # fails here if a tool is missing (lambda01 2026-12-09: no gfaffix)
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
W=/scratch/guarracino/tmp/phrs/satmask_call.${SLURM_JOB_ID:-$(hostname -s).$$}; mkdir -p $W/paf; trap 'rm -rf $W' EXIT; cd $W  # wfmash writes temporary files in the working directory
cp $F $W/flanks.fa.gz; cp $F.fai $W/flanks.fa.gz.fai; cp $F.gzi $W/flanks.fa.gz.gzi
echo "$(date) step 3: wfmash all-vs-1, $(wc -l < $W/flanks.fa.gz.fai) flanks"
cut -f1 $W/flanks.fa.gz.fai | while read seq; do
  s=$(echo "$seq" | tr ':@#-' '____')
  $WFMASH -p 95 --target-prefix "$seq" -t $T $W/flanks.fa.gz --quiet 2> $W/paf/$s.err | bgzip -l 9 -@ 4 > $W/paf/mouse.all-vs-$s.paf.gz
  [ -s $W/paf/$s.err ] && { echo "wfmash stderr for $seq:"; cat $W/paf/$s.err; }
  echo "  $seq: $(zcat $W/paf/mouse.all-vs-$s.paf.gz | wc -l) records"
done
echo "$(date) step 4: impg index + PHR call"
find $W/paf -name '*.paf.gz' | sort > $W/paf.list; wc -l < $W/paf.list
$IMPG index --alignment-list $W/paf.list -i $W/impg.idx -t $T
mkdir $W/bin; ln -s $IMPG $W/bin/impg; export PATH=$W/bin:$PATH; [ "$(command -v impg)" = $W/bin/impg ]
$PY $CALLER --paf-list $W/paf.list -i $W/impg.idx --fai $W/flanks.fa.gz.fai \
  --window 5000 --step 5000 --max 1000000 --min-identity 0.95 --min-output-length 3000 \
  --min-diff-chrs 2 --min-count 1 --min-consecutive-stop 4 --threads $T --verbose \
  --per-window-output $O/mouse.all-vs-all.p95.id95.len.per_window.tsv > $O/mouse.all-vs-all.p95.id95.len.tsv 2> $O/caller.log
echo "  PHR regions: $(awk -F'\t' 'NR>1 && $4!="."' $O/mouse.all-vs-all.p95.id95.len.tsv | wc -l) of $(($(wc -l < $O/mouse.all-vs-all.p95.id95.len.tsv) - 1)) flanks"
mkdir -p $O/paf; cp $W/paf/*.paf.gz $O/paf/
echo "$(date) step 5: PHR FASTA"
P=$W/mouse.telo_trimmed.p95.id95.fa
sed 1d $O/mouse.all-vs-all.p95.id95.len.tsv | cut -f 1,4,5 | awk '$2 != "."' | while read -r s a b; do
  samtools faidx $W/flanks.fa.gz "${s}:$((a + 1))-${b}" >> $P; done
bgzip -@ 8 -l 9 -f $P; samtools faidx $P.gz; echo "  PHR sequences: $(wc -l < $P.gz.fai)"
cp $P.gz $P.gz.fai $P.gz.gzi $O/
echo "$(date) step 6: pggb"
# One file per target set, then cat, as the original: with >> the CAST run replaced the B6 mappings (test job 2982111)
# (jobs 2979401 and 2981799 kept only the 6,269 CAST mappings of the published 14,421 + 6,269 = 20,690).
for h in 'B6#1#' 'CAST#2#'; do
  $WFMASH -p 90 -s 1000 -l 3000 -n 10 -k 15 -Y '#' -T "$h" --lower-triangular --hg-filter 1.0,0,99.9 -t $T $P.gz 2> $W/wf.err > $W/T.${h%%#*}.paf
  echo "  $h mappings: $(wc -l < $W/T.${h%%#*}.paf)"; [ -s $W/T.${h%%#*}.paf ]
  cat $W/wf.err; done
cat $W/T.B6.paf $W/T.CAST.paf > $W/combined.paf; echo "  combined mappings: $(wc -l < $W/combined.paf)"
pggb -i $P.gz -a $W/combined.paf -o $W/pggb -p 90 -v -D $W/tmp || { e=$?; mkdir -p $O/pggb_failed; cp $W/pggb/*.log $O/pggb_failed/; tail -30 $W/pggb/*.log; echo "FATAL pggb exit $e"; exit $e; }  # no -t, as the original (pggb default threads)
g=$(ls $W/pggb/*.smooth.final.og); n=$(basename $g .og)
echo "$(date) step 7: odgi similarity"
odgi similarity -i $g -t $T -P --all | gzip -9 > $W/pggb/$n.similarity.tsv.gz
echo "  pairs: $(zcat $W/pggb/$n.similarity.tsv.gz | wc -l)"
mkdir -p $O/pggb; cp $W/pggb/*.similarity.tsv.gz $W/pggb/*.params.yml $W/pggb/*.log $W/pggb/*.final.og $O/pggb/
cp $W/pggb/$n.similarity.tsv.gz $O/similarity.tsv.gz
echo "$(date) step 8: arm-level distance matrix (detect_communities.R)"
rscript $DB/scripts/community/detect_communities.R \
  --similarity $O/pggb/$n.similarity.tsv.gz --organism mouse --level arm --output-prefix $O/mouse > $O/detect_communities.log 2>&1
ls -la $O; date; echo done
