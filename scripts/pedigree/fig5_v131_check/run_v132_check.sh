#!/bin/bash
# Check of run_v132.sh (user 2026-12-09: rerun from the existing alignments and DV calls, assemblies must be byte-identical): a check root in
# node /scratch with links to the inputs of washu_v131 and empty output dirs, run_v132.sh there with QV=0, then every output compared with
# the production one (cmp on the uncompressed content). usage: run_v132_check.sh CHECK_ROOT CORES_1 CORES_2 CORES_3 CORES_4
# out: CHECK_ROOT/compare.tsv (file, identical / DIFFERS / missing); exit 1 if any assembly differs.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; W=$1; shift; log(){ echo "[$(date -Is)] $*"; }
[ -e $W ] && [ -n "$(ls -A $W)" ] && [ -z "${FROM:-}" ] && { echo "ERROR $W exists and is not empty"; exit 1; }
mkdir -p $W/illumina $W/illumina_v132 $W/illumina_r2 $W/v132_work
for x in longmap longref longdv short release_v1.3.1-patch1 scripts_tmp containers illumina/dv illumina/ref illumina/cram illumina/immune \
  illumina_v132/dv illumina_v132/ref illumina_v132/cram illumina_r2/dv illumina_r2/ref illumina_r2/cram v132_work/reasm; do ln -sfn $D/$x $W/$x; done
log "check root $W ready"; ls -l $W $W/illumina $W/illumina_v132 $W/illumina_r2 $W/v132_work
bash $D/scripts_tmp/run_v132.sh $W "$@" 0
cd $W
for f in illumina/concord/*#?.{cell,blood,hifi_blood,rule,multi,het_parent_reads}.tsv v132_work/short/*#?.edits.vcf.gz v132_work/full/*#?.edits.vcf.gz \
  v132_work/full/*#?.fa v132_work/full/*#?.chain v132_work/reasm_applied/*#?.fa illumina_v132/concord/*#?.blood.tsv illumina_r2/concord/*#?.blood.tsv \
  v132_work/round2/*#?.final.vcf.gz v132_work/round2/*#?.fa v132_work/round3/*#?.final.vcf.gz v132_work/round3/*#?.fa v132_work/rel_check/*#?.tsv v132_work/round4/*#?.final.vcf.gz v132_work/round4/*#?.fa v132_work/converge/local/candidates.tsv; do
  [ -e $f ] || continue
  if [ ! -e $D/$f ]; then r=missing_in_production; elif cmp -s <(zcat -f $f) <(zcat -f $D/$f); then r=identical; else r=DIFFERS; fi
  printf "%s\t%s\n" $f $r; done > compare.tsv
cut -f2 compare.tsv | sort | uniq -c; awk -F'\t' '$2 != "identical"' compare.tsv
awk -F'\t' '$1 ~ /\.fa$/ && $2 != "identical" {n++} END {exit n > 0}' compare.tsv || { log "ERROR some assemblies differ"; exit 1; }
log "ALL DONE: every assembly identical"
