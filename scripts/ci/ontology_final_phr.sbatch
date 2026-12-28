#!/usr/bin/env bash
#SBATCH --job-name=ontofin
#SBATCH --partition=allnodes
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=12:00:00
# The V7 CHM13 physical-copy ontology on the final PHR set, then R1-M9 on it: (1) ontology_final_phr.py (regression with
# the frozen 37-interval BED, then the final BED through the unchanged V7 code); (2) m9_matched_sd_enrichment.py with
# the final BED (M9_PHR_FROZEN=0, PHR target checked against step 1) and the final matched-SD pairs.
# Staging as m9_matched_sd_enrichment.sbatch: the large V6 ledgers come from the moosefs mirror git history by blob id.
# usage: sbatch ontology_final_phr.sbatch IN_DIR OUT_BASE PAIRS
#   IN_DIR: ontology_final_phr.py one_copy_per_locus.py m9_matched_sd_enrichment.py chm13.phrs.v7_37intervals.bed chm13.phrs.final.bed PAIRS
#   v6/ v7/ ref/ data/ (as m9_matched_sd_enrichment.sbatch)
set -euxo pipefail
IN=$1; OUT_BASE=$2; PAIRS=$3
test -s "$IN/$PAIRS"; test -s "$IN/chm13.phrs.final.bed"; test -s "$IN/chm13.phrs.v7_37intervals.bed"
MIRROR=/moosefs/erikg/phrs
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
W=/scratch/guarracino/tmp/phrs/ontofin.$SLURM_JOB_ID
E=$W/repo/paper_prep/_brainstorming/chm13_copy_enrichment
trap 'st=$?; echo "exit status $st at line $LINENO $(date "+%F %T %Z")"; if [ $st -ne 0 ] && [ -d "$W/out" ]; then cp -r "$W/out" "$OUT_BASE/failed.$SLURM_JOB_ID"; fi; rm -rf "$W"' EXIT
echo "start $(date '+%F %T %Z') host $(hostname) job $SLURM_JOB_ID IN $IN OUT_BASE $OUT_BASE PAIRS $PAIRS"
test ! -e "$OUT_BASE/out.$SLURM_JOB_ID"
mkdir -p "$E/ontology_v6/results/release" "$E/ontology_v7" "$W/repo/data" "$W/out"
for b in 640e4289b516674c1307135c4751317e3065b6ab:ontology_v6/GENOMEWIDE_SOURCE_MAP.tsv.gz \
         ed2f318a12fd66c60e7258af37f11be7f4ab039b:ontology_v6/PHYSICAL_COPY_TERM_EDGES.tsv.gz \
         d153606add39dc686119708959108a0ac38ece82:ontology_v6/COPY_SOURCE_EVIDENCE.tsv.gz \
         a0782a2364ecb9e577e24843ac25c66b4e2f54ba:ontology_v6/results/release/EXACT_TERM_CONTRIBUTORS.tsv.gz \
         e7983daa18437235f549698eea9fc8d33cfc9cf8:ontology_v6/results/release/RELEASE_SHA256.tsv; do
  git -C "$MIRROR" cat-file blob "${b%%:*}" > "$E/${b#*:}"
done
cp "$IN"/v6/* "$E/ontology_v6/"; cp "$IN"/v7/* "$E/ontology_v7/"; cp "$IN"/data/* "$W/repo/data/"
find "$W/repo" -type f -exec sha256sum {} +
echo "ontology on the final PHR set start $(date '+%F %T %Z')"
$PY "$IN/ontology_final_phr.py" "$E/ontology_v7" "$E/ontology_v6/COPY_SOURCE_EVIDENCE.tsv.gz" "$IN/chm13.phrs.v7_37intervals.bed" \
  "$IN/chm13.phrs.final.bed" "$W/out/v7final" 2> >(tee "$W/out/v7final.log" >&2)
echo "ontology on the final PHR set end $(date '+%F %T %Z')"
if [ "${ONLY_OWN_ANNOTATION:-0}" = 1 ]; then cp -r "$W/out" "$OUT_BASE/out.$SLURM_JOB_ID"; echo "only own annotation: done $(date '+%F %T %Z')"; exit 0; fi  # the duplication control is not run on this subset
echo "M9 on the final PHR set start $(date '+%F %T %Z')"
M9_PHR_FROZEN=0 $PY "$IN/m9_matched_sd_enrichment.py" "$E/ontology_v7" "$IN/chm13.phrs.final.bed" "$IN/$PAIRS" \
  "$W/out/v7final/TERM_RESULTS.tsv.gz" "$W/out/m9sd" 2> >(tee "$W/out/m9sd.log" >&2)
echo "M9 on the final PHR set end $(date '+%F %T %Z')"
cp -r "$W/out" "$OUT_BASE/out.$SLURM_JOB_ID"
ls -la "$OUT_BASE/out.$SLURM_JOB_ID" "$OUT_BASE/out.$SLURM_JOB_ID/v7final" "$OUT_BASE/out.$SLURM_JOB_ID/m9sd"
echo "done $(date '+%F %T %Z')"
