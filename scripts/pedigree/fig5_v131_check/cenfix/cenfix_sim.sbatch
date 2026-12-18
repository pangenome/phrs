#!/usr/bin/env bash
#SBATCH --cpus-per-task=48
#SBATCH --mem=480G
#SBATCH --time=6:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
# Pedigree scan steps 6-7 (2 kb depth windows, IMPG similarity class winners) of fig5_similarity_s.sbatch, unchanged commands and
# parameters, on the existing step-5 output (CID.18to18.paf.gz of the v1.3.2 run), with a chosen centromere BED.
# usage: cenfix_sim.sbatch CID INPUTS_DIR OLD_N18_DIR CEN_BED OUT_DIR
#   OLD_N18_DIR: v132/n18/T (filtered_paf/ input; beds/, summaries/, outputs/ compared with the new ones, never written)
#   OUT_DIR: new directory (refuses an existing one)
set -euxo pipefail
CID=$1; IN=$2; OLD=$3; CEN=$4; OUT=$5; N=18
IMPG=/home/erikg/.cargo/bin/impg; PIGZ=/usr/bin/pigz
FS=/moosefs/erikg/phrs/paper_prep/_brainstorming/fig5_pre_impg_depth_filtered_similarity/scripts
T=$SLURM_CPUS_PER_TASK
log () { echo "[$(date -Is)] $*"; }
[ ! -e "$OUT" ] || { echo "ERROR $OUT exists"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/cenfix.XXXX); trap 'rc=$?; rm -rf "$W"; echo "exit status $rc"' EXIT
export LC_ALL=C RAYON_NUM_THREADS=$T OMP_NUM_THREADS=$T
log "host $(hostname) job $SLURM_JOB_ID cid $CID inputs $IN old $OLD centromere bed $CEN out $OUT work $W threads $T python $(python3 --version 2>&1)"
$IMPG --version; md5sum $IMPG $FS/filter_query_windows_by_paf_depth.py $FS/filter_impg_similarity_class_winners.py "$CEN" \
  "$OLD/filtered_paf/$CID.$N""to$N.paf.gz" "$IN/$CID.query.fa.fai" "$IN/$CID.target.fa.fai"
log "centromere rows used by the filter (label contains centromere): $(grep -ic centromere "$CEN")"
cp "$IN/$CID.query.fa" "$IN/$CID.query.fa.fai" "$IN/$CID.target.fa" "$IN/$CID.target.fa.fai" "$OLD/filtered_paf/$CID.${N}to${N}.paf.gz" \
   "$FS/filter_query_windows_by_paf_depth.py" "$FS/filter_impg_similarity_class_winners.py" "$W/"
cp "$CEN" "$W/cen.bed"; cd "$W"
log "staged; filtered PAF lines $($PIGZ -dc -p $T $CID.${N}to${N}.paf.gz | wc -l)"
log "step6 2kb depth windows"
python3 filter_query_windows_by_paf_depth.py --paf "$CID.${N}to${N}.paf.gz" \
  --query-fai "$CID.query.fa.fai" --centromere-bed cen.bed \
  --out-bed "$CID.query_2000bp.bed" --report "$CID.depth_report.tsv" --summary "$CID.depth_summary.tsv" \
  --window-size 2000 --min-depth 1 --max-depth 100 --interchrom-only --pigz-threads $T
log "windows kept $(wc -l < $CID.query_2000bp.bed); dropped by reason: $(awk -F'\t' 'NR > 1 && $5 == "DROP" {n[$6]++} END {for (r in n) printf "%s %d; ", r, n[r]}' $CID.depth_report.tsv)"
log "centromere windows per contig: $(awk -F'\t' '$6 == "centromere" {n[$1]++} END {for (c in n) printf "%s %d; ", c, n[c]}' $CID.depth_report.tsv)"
log "step7 impg similarity class winners"
$IMPG similarity --alignment-files "$CID.${N}to${N}.paf.gz" --target-bed "$CID.query_2000bp.bed" \
  --sequence-files "$CID.query.fa" "$CID.target.fa" --gfa-engine poa --no-merge \
  --num-mappings many:many --scaffold-jump 0 --threads $T 2> impg.stderr \
  | python3 filter_impg_similarity_class_winners.py --max-candidates 5000 --skip-report "$CID.class_skip.tsv" \
  | $PIGZ -p $T > "$CID.class_winners.impg_similarity.tsv.gz"
gzip -t "$CID.class_winners.impg_similarity.tsv.gz"
log "impg stderr lines $(wc -l < impg.stderr), ERROR/WARN lines $(grep -c -E 'ERROR|WARN' impg.stderr || [ $? -eq 1 ])"; grep -E 'ERROR|WARN' impg.stderr | head -20 || [ $? -eq 1 ]
log "class_winners lines=$($PIGZ -dc "$CID.class_winners.impg_similarity.tsv.gz" | wc -l) skipped=$(($(wc -l < "$CID.class_skip.tsv")-1))"
# comparison with the v1.3.2 run (equal = the step reproduces with this BED)
for f in beds/$CID.query_2000bp.bed summaries/$CID.depth_report.tsv summaries/$CID.depth_summary.tsv summaries/$CID.class_skip.tsv; do
  b=$(basename $f); if cmp -s $b "$OLD/$f"; then log "SAME $b as $OLD/$f"; else log "DIFF $b vs $OLD/$f (lines $(wc -l < $b) vs $(wc -l < $OLD/$f))"; fi; done
a=$($PIGZ -dc $CID.class_winners.impg_similarity.tsv.gz | md5sum | cut -c1-32); b=$($PIGZ -dc $OLD/outputs/$CID.class_winners.impg_similarity.tsv.gz | md5sum | cut -c1-32)
[ $a = $b ] && log "SAME class winners content md5 $a" || log "DIFF class winners content md5 $a vs $b"
mkdir -p "$OUT"/{beds,outputs,summaries}
cp "$CID.query_2000bp.bed" "$OUT/beds/"; cp "$CID.class_winners.impg_similarity.tsv.gz" "$OUT/outputs/"
gzip -c impg.stderr > "$OUT/summaries/$CID.impg_stderr.gz"
cp "$CID.depth_report.tsv" "$CID.depth_summary.tsv" "$CID.class_skip.tsv" cen.bed "$OUT/summaries/"
log "DONE $CID -> $OUT"
