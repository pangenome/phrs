#!/bin/bash
#SBATCH -J phr_b6xy
#SBATCH -p workers,tux
#SBATCH -c 48
#SBATCH --mem=120G
#SBATCH -t 24:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# Mouse PHR call on one haploid C57BL/6J genome (user 2026-12-21): steps 1-8 of scripts/mouse_pipeline/run_mouse_1Mb_pipeline.sh (job 1691805, the
# paper's call on B6 + CAST) with the same tools and parameters, on B6.PanSN.fa chr1-19 (Keane) + mhaESC v1.1 ChrX, ChrY named B6#1#chrX, B6#1#chrY.
# Step 4 uses the impg (0.4.1 f773342) and caller (md5 c9799c9a, = scripts/phr-detection/) of the final human PHR set, because the March impg
# build (/moosefs/guarracino/git/impg/target/release) was deleted on 2026-09-24; mouse parameters unchanged (--min-count 1).
# Other changes besides the input: no CAST, so an empty CAST telomere table in step 2, and in step 5 each PHR sequence gets its own PanSN sample
# prefix (B6.<end>#1#<end>:a-b, user 2026-12-21): wfmash -Y '#' skips mappings within one prefix, so with the single prefix B6#1# step 6 had
# 0 mappings (March: B6 vs CAST only). No wfmash -T either: a target prefix puts all sequences in one group (0 mappings, job 2995870). The community script reads chromosome (first chr[0-9XYM]+) and arm (_parm/_qarm) from the same name.
# With FLANKS=trimmed_flanks.fa.gz and OUT=dir in the environment it starts from those flanks at step 3 (satellite-masked call).
set -euxo pipefail
date; hostname
D=/moosefs/guarracino/HPRCv2; S=$D/scripts; R=$D/PHR_III/mouse_T2T/b6remap; O=${OUT:-$R/phr_1Mb}; FLANK=1000000
SEQTK=/moosefs/guarracino/git/seqtk/seqtk; WFMASH=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash; IMPG=/gnu/store/p8prk9q2g3cp4331xh0gkylyk2zv0lvn-impg-0.4.1-1.f773342/bin/impg; CALLER=$D/PHR_III/flank5mb/check/mask/find-multichr-regions-incremental.py
export PATH="/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin:/moosefs/guarracino/pggb_wfmash023/seqwish/bin:/moosefs/guarracino/pggb_wfmash023/smoothxg/bin:/gnu/store/4yjldswcvgyna7hzpiqdlr7q5ll50c4m-gfaffix-0.2.1/bin:/gnu/store/310psr9h9kzzd4lbssxrzjg53zhqjxrq-time-1.9/bin:/moosefs/guarracino/pggb_wfmash023/smoothxg/deps/odgi/bin:/moosefs/guarracino/pggb_wfmash023/pggb:/moosefs/guarracino/condatools/hicexplorer/3.7.4/bin:$PATH"  # samtools, bgzip, python3 from the hicexplorer envd in the PATH of job 1691805
RP=/gnu/store/0hfxwjm2jip5i3ydmyy60w44cy466283-profile; r () { env R_LIBS_SITE=$RP/site-library R_LIBS_USER=/nonexistent $RP/bin/Rscript "$@"; }  # R of the human community calls
r -e 'for (p in c("tidyverse", "cluster", "igraph", "optparse")) cat(p, format(packageVersion(p)), "\n")'
which samtools bgzip python3 pigz odgi pggb wfmash seqwish smoothxg gfaffix time bc; gfaffix --version  # pggb exits without a message when GNU time is missing (the nodes have none); gfaffix 0.2.1, as in the final human graph; the build used in March was deleted on 2026-09-24
[ ! -e $O ] || { echo "ERROR $O exists, never overwrite"; exit 1; }
T=$O.part.$SLURM_JOB_ID; W=/scratch/guarracino/tmp/phrs/phrb6xy.$SLURM_JOB_ID; mkdir -p $W $T; trap 'rm -rf $W' EXIT
log () { echo "$(date '+%F %T %Z') $*"; }
if [ -n "${FLANKS:-}" ]; then log "flanks given: $FLANKS"; for x in "" .fai .gzi; do cp $FLANKS$x $T/mouse_subtelo_1Mb_trimmed.fa.gz$x; done; else
log "step 0: genome"; G=$W/B6XY.PanSN.fa
cat $D/data/mouse_T2T/B6.PanSN.fa > $G; zcat $R/mhaesc/mhaESC_v1.1.XY.fa.gz | sed -E 's/^>(chr[XY])$/>B6#1#\1/' >> $G; samtools faidx $G
grep "^B6#1#chr" $G.fai | cut -f1,2 | tee $T/genome_chromosomes.tsv; [ $(grep -c "^B6#1#chr" $G.fai) -eq 21 ]
log "step 1: 1 Mb flanks"
grep "^B6#1#chr" $G.fai | while read -r chr chrlen _o _lb _lw; do
  c=${chr#B6#1#}; [ "$chrlen" -ge $((FLANK*2)) ] || { echo "ERROR $chr shorter than 2 Mb" >&2; exit 1; }
  echo ">B6#1#${c}_start:1-${FLANK}"; samtools faidx $G "${chr}:1-${FLANK}" | grep -v "^>" | tr 'a-z' 'A-Z'
  e=$((chrlen - FLANK + 1)); echo ">B6#1#${c}_end:${e}-${chrlen}"; samtools faidx $G "${chr}:${e}-${chrlen}" | grep -v "^>" | tr 'a-z' 'A-Z'
done > $T/mouse_subtelo_1Mb.fa
samtools faidx $T/mouse_subtelo_1Mb.fa; log "flanks $(wc -l < $T/mouse_subtelo_1Mb.fa.fai)"
log "step 2: telomeres"
$SEQTK telo $G > $W/telo.all.tsv; grep "^B6" $W/telo.all.tsv > $T/B6.telo.tsv; : > $T/CAST.telo.tsv
log "telomere tracts $(wc -l < $T/B6.telo.tsv)"; cat $T/B6.telo.tsv
python3 $S/trim_mouse_flanks.py --flanks $T/mouse_subtelo_1Mb.fa --b6-telo $T/B6.telo.tsv --cast-telo $T/CAST.telo.tsv --output $T/mouse_subtelo_1Mb_trimmed.fa
sed -i 's/_start:/_parm:/g; s/_end:/_qarm:/g' $T/mouse_subtelo_1Mb_trimmed.fa
bgzip -@ 8 -l 9 $T/mouse_subtelo_1Mb_trimmed.fa; samtools faidx $T/mouse_subtelo_1Mb_trimmed.fa.gz; cut -f1,2 $T/mouse_subtelo_1Mb_trimmed.fa.gz.fai
fi
log "step 3: wfmash all-vs-1"
mkdir -p $T/all-vs-all.p95
cut -f1 $T/mouse_subtelo_1Mb_trimmed.fa.gz.fai | while read seq; do q=$(echo "$seq" | tr ':@#-' '____')
  $WFMASH -p 95 --target-prefix "$seq" -t 48 $T/mouse_subtelo_1Mb_trimmed.fa.gz --quiet 2> $W/wf.err | bgzip -l 9 -@ 4 > $T/all-vs-all.p95/mouse.all-vs-${q}.paf.gz
  [ ! -s $W/wf.err ] || { echo "wfmash stderr for $seq:"; cat $W/wf.err; }; done
log "PAFs $(ls $T/all-vs-all.p95/*.paf.gz | wc -l), records $(zcat $T/all-vs-all.p95/*.paf.gz | wc -l)"
log "step 4: impg + PHR detection"
find $T/all-vs-all.p95 -name '*.paf.gz' > $T/all-vs-all.p95.paf.list
$IMPG index --alignment-list $T/all-vs-all.p95.paf.list -i $W/idx.impg -t 48
mkdir -p $W/bin; ln -s $IMPG $W/bin/impg; export PATH=$W/bin:$PATH; [ "$(command -v impg)" = $W/bin/impg ]; log "impg $(impg --version), caller md5 $(md5sum < $CALLER | cut -c1-32)"
python3 $CALLER --paf-list $T/all-vs-all.p95.paf.list -i $W/idx.impg --fai $T/mouse_subtelo_1Mb_trimmed.fa.gz.fai \
  --window 5000 --step 5000 --max 1000000 --min-identity 0.95 --min-output-length 3000 --min-diff-chrs 2 --min-count 1 --min-consecutive-stop 4 \
  --threads 48 --verbose --per-window-output $T/mouse.all-vs-all.p95.id95.len.per_window.tsv > $T/mouse.all-vs-all.p95.id95.len.tsv
log "PHR regions $(awk -F'\t' 'NR>1 && $4!="."' $T/mouse.all-vs-all.p95.id95.len.tsv | wc -l) of $(( $(wc -l < $T/mouse.all-vs-all.p95.id95.len.tsv) - 1 )) ends"
log "step 5: PHR sequences"; P=$T/mouse.telo_trimmed.p95.id95.fa
sed 1d $T/mouse.all-vs-all.p95.id95.len.tsv | cut -f1,4,5 | awk '$2 != "."' | while read -r s a b; do samtools faidx $T/mouse_subtelo_1Mb_trimmed.fa.gz "${s}:$((a + 1))-${b}"; done | sed -E 's/^>B6#1#([^:]+)/>B6.\1#1#\1/' > $P
[ $(grep '^>' $P | cut -d'#' -f1 | sort -u | wc -l) -eq $(grep -c '^>' $P) ] || { echo 'ERROR PHR sequence prefixes not unique' >&2; exit 1; }; grep '^>' $P
bgzip -@ 24 -l 9 -f $P; samtools faidx $P.gz; log "PHR sequences $(wc -l < $P.gz.fai)"
log "step 6: pggb (-a -n 10 -p 90 -v)"; PG=$T/pggb_1Mb; mkdir -p $PG
$WFMASH -p 90 -s 1000 -l 3000 -n 10 -k 15 -Y '#' --lower-triangular --hg-filter 1.0,0,99.9 -t 48 $P.gz 2> $W/wf6.err > $W/T1.paf; cat $W/wf6.err
log "B6 end-to-end mappings $(wc -l < $W/T1.paf)"; [ -s $W/T1.paf ]
pggb -i $P.gz -a $W/T1.paf -o $PG -p 90 -v -D $W
log "step 7: odgi similarity"; g=$(ls $PG/*.smooth.final.og | head -1); n=$(basename $g .og)
odgi similarity -i $g -t 48 -P --all | pigz -9 > $PG/$n.similarity.tsv.gz; log "similarity rows $(zcat $PG/$n.similarity.tsv.gz | wc -l)"
log "step 8: communities"; mkdir -p $T/similarity_1Mb
r $S/community/detect_communities.R --similarity $PG/$n.similarity.tsv.gz --organism mouse --level arm --output-prefix $T/similarity_1Mb/mouse
mv $T $O; log done
