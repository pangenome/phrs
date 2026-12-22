#!/usr/bin/env bash
#SBATCH --job-name=m9fam
#SBATCH --partition=allnodes
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=12:00:00
# R1-M9 with copies collapsed to families (m9_family_collapsed.py) on the final PHR set. Staging as ontology_final_phr.sbatch:
# the large V6 ledgers come from the moosefs mirror git history by blob id, the rest from its IN_DIR.
# The node work dir /scratch/guarracino/tmp/phrs/m9fam.JOBID is left in place (no deletion by the job).
# usage: sbatch m9_family_collapsed.sbatch SCRIPT IN_DIR REF_TERM_RESULTS OUT_BASE
set -euxo pipefail
SCRIPT=$1; IN=$2; REF=$3; OUT_BASE=$4
test -s "$SCRIPT"; test -s "$IN/chm13.phrs.final.bed"; test -s "$REF"
MIRROR=/moosefs/erikg/phrs
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
W=/scratch/guarracino/tmp/phrs/m9fam.$SLURM_JOB_ID
E=$W/repo/paper_prep/_brainstorming/chm13_copy_enrichment
trap 'st=$?; echo "exit status $st at line $LINENO $(date "+%F %T %Z")"; if [ $st -ne 0 ] && [ -d "$W/out" ]; then cp -r "$W/out" "$OUT_BASE/failed.$SLURM_JOB_ID"; fi' EXIT
echo "start $(date '+%F %T %Z') host $(hostname) job $SLURM_JOB_ID SCRIPT $SCRIPT IN $IN REF $REF OUT_BASE $OUT_BASE"
test ! -e "$OUT_BASE/out.$SLURM_JOB_ID"
mkdir -p "$E/ontology_v6/results/release" "$E/ontology_v7" "$W/repo/data"
for b in 640e4289b516674c1307135c4751317e3065b6ab:ontology_v6/GENOMEWIDE_SOURCE_MAP.tsv.gz \
         ed2f318a12fd66c60e7258af37f11be7f4ab039b:ontology_v6/PHYSICAL_COPY_TERM_EDGES.tsv.gz \
         d153606add39dc686119708959108a0ac38ece82:ontology_v6/COPY_SOURCE_EVIDENCE.tsv.gz \
         a0782a2364ecb9e577e24843ac25c66b4e2f54ba:ontology_v6/results/release/EXACT_TERM_CONTRIBUTORS.tsv.gz \
         e7983daa18437235f549698eea9fc8d33cfc9cf8:ontology_v6/results/release/RELEASE_SHA256.tsv; do
  git -C "$MIRROR" cat-file blob "${b%%:*}" > "$E/${b#*:}"
done
cp "$IN"/v6/* "$E/ontology_v6/"; cp "$IN"/v7/* "$E/ontology_v7/"; cp "$IN"/data/* "$W/repo/data/"; cp "$SCRIPT" "$(dirname "$SCRIPT")/one_copy_per_locus.py" "$REF" "$IN/chm13.phrs.final.bed" "$W/"
find "$W" -type f -exec sha256sum {} +
echo "family-collapsed M9 start $(date '+%F %T %Z')"
$PY "$W/$(basename $SCRIPT)" "$E/ontology_v7" "$W/chm13.phrs.final.bed" "$W/$(basename $REF)" "$W/out" 2> >(tee "$W/m9fam.log" >&2)
mv "$W/m9fam.log" "$W/out/"
echo "family-collapsed M9 end $(date '+%F %T %Z')"
cp -r "$W/out" "$OUT_BASE/out.$SLURM_JOB_ID"
ls -la "$OUT_BASE/out.$SLURM_JOB_ID"
echo "done $(date '+%F %T %Z')"
