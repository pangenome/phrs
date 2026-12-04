#!/usr/bin/env bash
#SBATCH --job-name=m9sd
#SBATCH --partition=allnodes
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=12:00:00
# R1-M9: (1) rerun the committed V7 CHM13 copy-number-aware enrichment from its frozen V6 inputs and check every output
# against the committed V7 manifest; (2) run m9_matched_sd_enrichment.py (PHR, matched non-subtelomeric SD control,
# SD-defined PHR loci). The large V6 ledgers were removed from the repo history on 2026-07-17; we take them from the
# history of the moosefs mirror git repository by blob id and check their sha256 against the V6 audited manifest.
# usage: sbatch m9_matched_sd_enrichment.sbatch IN_DIR OUT_BASE
#   IN_DIR holds: m9_matched_sd_enrichment.py, chm13.phrs.v7_37intervals.bed, chm13_msd_cen_c0.5.pairs.tsv,
#   v6/ (FROZEN_HYPOTHESES.tsv.gz FROZEN_HYPOTHESES.json PRE_RUN_V6_AUDITED_RELEASE.sha256.tsv V6_VALIDATION.json),
#   v7/ (v7_copy_enrichment.py V7_RUN_PROTOCOL.md test_v7_copy_enrichment.py), ref/ (committed V7 outputs + manifest),
#   data/ (hprcv2.1Mb.subtelo.arm-leiden.communities.tsv chm13v2.0_cytobands_allchrs.bed)
set -euxo pipefail
IN=$1; OUT_BASE=$2; PAIRS=$3   # matched-SD pairs table, file name inside $IN
test -s "$IN/$PAIRS"
MIRROR=/moosefs/erikg/phrs
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
W=/scratch/guarracino/tmp/phrs/m9sd.$SLURM_JOB_ID
E=$W/repo/paper_prep/_brainstorming/chm13_copy_enrichment
trap 'st=$?; echo "exit status $st at line $LINENO $(date "+%F %T %Z")"; if [ $st -ne 0 ] && [ -d "$W/out" ]; then cp -r "$W/out" "$OUT_BASE/failed.$SLURM_JOB_ID"; fi; rm -rf "$W"' EXIT
echo "start $(date '+%F %T %Z') host $(hostname) job $SLURM_JOB_ID IN $IN OUT_BASE $OUT_BASE PAIRS $PAIRS"
test ! -e "$OUT_BASE/out.$SLURM_JOB_ID"
mkdir -p "$E/ontology_v6/results/release" "$E/ontology_v7" "$W/repo/data" "$W/out"
for b in 640e4289b516674c1307135c4751317e3065b6ab:ontology_v6/GENOMEWIDE_SOURCE_MAP.tsv.gz \
         ed2f318a12fd66c60e7258af37f11be7f4ab039b:ontology_v6/PHYSICAL_COPY_TERM_EDGES.tsv.gz \
         a0782a2364ecb9e577e24843ac25c66b4e2f54ba:ontology_v6/results/release/EXACT_TERM_CONTRIBUTORS.tsv.gz \
         e7983daa18437235f549698eea9fc8d33cfc9cf8:ontology_v6/results/release/RELEASE_SHA256.tsv; do
  git -C "$MIRROR" cat-file blob "${b%%:*}" > "$E/${b#*:}"
done
cp "$IN"/v6/* "$E/ontology_v6/"
cp "$IN"/v7/* "$E/ontology_v7/"
cp "$IN"/data/* "$W/repo/data/"
find "$W/repo" -type f -exec sha256sum {} +
# the V6 audited sha256 of the two large ledgers must match before anything runs (V7 checks this again itself)
for f in GENOMEWIDE_SOURCE_MAP.tsv.gz PHYSICAL_COPY_TERM_EDGES.tsv.gz; do
  want=$(awk -v f=$f '$1 == f {print $3}' "$E/ontology_v6/PRE_RUN_V6_AUDITED_RELEASE.sha256.tsv")
  got=$(sha256sum "$E/ontology_v6/$f" | cut -d' ' -f1)
  echo "$f audited $want staged $got"; test "$want" = "$got"
done
# (1) V7 rerun in the staged tree; run() writes its outputs next to the script
echo "V7 rerun start $(date '+%F %T %Z')"
(cd "$E/ontology_v7" && $PY v7_copy_enrichment.py run) > "$W/out/v7_rerun.json"
echo "V7 rerun end $(date '+%F %T %Z')"; cat "$W/out/v7_rerun.json"
tail -n +2 "$IN/ref/OUTPUT_MANIFEST.sha256.tsv" | while IFS=$'\t' read -r p bytes sha; do
  got=$(sha256sum "$E/ontology_v7/$p" | cut -d' ' -f1)
  if [[ $p == *.gz ]]; then zgot=$(zcat "$E/ontology_v7/$p" | sha256sum | cut -d' ' -f1); zwant=$(zcat "$IN/ref/$p" | sha256sum | cut -d' ' -f1); else zgot=$got; zwant=$sha; fi
  echo -e "$p\tcommitted_sha256\t$sha\trerun_sha256\t$got\tfile_identical\t$([ "$got" = "$sha" ] && echo 1 || echo 0)\tcontent_identical\t$([ "$zgot" = "$zwant" ] && echo 1 || echo 0)"
done | tee "$W/out/v7_rerun_vs_committed.tsv"
cp "$E/ontology_v7/V7_VALIDATION.json" "$E/ontology_v7/FINAL_V7_REPORT.md" "$W/out/"
# (2) the three targets through the same V7 inference code
echo "M9 SD enrichment start $(date '+%F %T %Z')"
$PY "$IN/m9_matched_sd_enrichment.py" "$E/ontology_v7" "$IN/chm13.phrs.v7_37intervals.bed" \
  "$IN/$PAIRS" "$IN/ref/TERM_RESULTS.tsv.gz" "$W/out/m9sd" 2> >(tee "$W/out/m9sd.log" >&2)
echo "M9 SD enrichment end $(date '+%F %T %Z')"
cp -r "$W/out" "$OUT_BASE/out.$SLURM_JOB_ID"
ls -la "$OUT_BASE/out.$SLURM_JOB_ID" "$OUT_BASE/out.$SLURM_JOB_ID/m9sd"
echo "done $(date '+%F %T %Z')"
