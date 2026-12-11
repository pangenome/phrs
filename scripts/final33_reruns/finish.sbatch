#!/bin/bash
#SBATCH -J f33fin
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# After the reruns: telomere length on the final set, community tiers (754-seed partition), every letter/paper number for the
# regression (March input) and the final set, field-by-field regression against the published outputs, md5 of the outputs.
# Writes $R/report/; exits 1 at the end if any expected output is missing or any regression differs.
set -euxo pipefail
R=/moosefs/guarracino/HPRCv2/PHR_III/final33_reruns; P=/moosefs/guarracino/HPRCv2/PHR_III; S=$R/scripts
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
K754=$R/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.freq754.tsv; ED=$R/data/ED_community_tier_table.tsv
log () { echo "[$(date '+%F %T %Z')] $*"; }
mkdir -p $R/report; cd $R/report; bad=0
miss () { for f in "$@"; do [ -s $f ] || { log "MISSING $f"; bad=1; }; done; }
miss $R/regression/divergence/hprc_het.json $R/regression/divergence/telomere_end_curves.json $R/final/divergence/hprc_het.json $R/final/divergence/telomere_end_curves.json \
  $R/regression/conversion/agg/null.log $R/final/conversion/agg/null.log $R/regression/published_chunks/agg/null.log \
  $R/regression/duplicon/duplicon_monophyly_pangenome.json $R/final/duplicon/duplicon_monophyly_pangenome.json
# final telomere length (the 18,794 windows, final divergence)
if [ -s $R/final/divergence/hprc_het.json ] && [ ! -e $R/final/telo ]; then
  mkdir -p $R/final/telo.part; $PY $S/telomere_length_by_end.py --telo-dir /moosefs/pangenomes/HPRCv2/telomeres --fai $R/lists/final.fai --het $R/final/divergence/hprc_het.json \
    --communities $K754 --out $R/final/telo.part/telomere_length_by_end.tsv > $R/final/telo.part/telomere_length_by_end.txt 2> $R/final/telo.part/telomere_length_by_end.log
  cat $R/final/telo.part/telomere_length_by_end.log; mv $R/final/telo.part $R/final/telo
fi
for m in regression final; do
  [ -s $R/$m/divergence/hprc_het.json ] && $PY $S/community_tiers.py $R/$m/divergence/hprc_het.json $K754 $ED tiers.$m.tsv
  args=""; [ -s $R/$m/divergence/hprc_het.json ] && args="$args --het $R/$m/divergence/hprc_het.json --curves $R/$m/divergence/telomere_end_curves.json --tiers tiers.$m.tsv"
  [ -s $R/$m/telo/telomere_length_by_end.txt ] && args="$args --telo $R/$m/telo/telomere_length_by_end.txt"
  [ -s $R/$m/conversion/agg/null.log ] && args="$args --conv $R/$m/conversion/agg"
  [ -s $R/$m/duplicon/duplicon_monophyly_pangenome.json ] && args="$args --dup $R/$m/duplicon/duplicon_monophyly_pangenome.json --remove $P/pggb_final33/remove33.txt"
  $PY $S/final33_numbers.py $args > numbers.$m.tsv; log "numbers.$m.tsv: $(wc -l < numbers.$m.tsv) rows"
done
[ -s $R/regression/published_chunks/agg/null.log ] && $PY $S/final33_numbers.py --conv $R/regression/published_chunks/agg > numbers.published_chunks.tsv
{
  [ -s $R/regression/divergence/hprc_het.json ] && $PY $S/final33_regress.py het $R/regression/divergence/hprc_het.json /moosefs/erikg/phrs_tmp/hprc_het_final.json
  [ -s $R/regression/divergence/telomere_end_curves.json ] && $PY $S/final33_regress.py curves $R/regression/divergence/telomere_end_curves.json /moosefs/erikg/phrs_tmp/telomere_end_curves.json
  [ -s tiers.regression.tsv ] && { cmp tiers.regression.tsv $ED && echo "tiers: IDENTICAL to $ED" || echo "tiers: DIFFERENT from $ED"; }
  [ -s $R/regression/duplicon/duplicon_monophyly_pangenome.json ] && $PY $S/final33_regress.py dup $R/regression/duplicon/duplicon_monophyly_pangenome.json $P/conversion/m1c_fam/duplicon_monophyly_pangenome.json
  if [ -d $R/regression/conversion/scan ]; then n=0; d=0
    for i in $(seq 1 200); do for s in bins tracts; do n=$((n + 1)); cmp -s $R/regression/conversion/scan/chunk_$i.$s.tsv $P/conversion/all/out/chunk_$i.$s.tsv || { d=$((d + 1)); echo "DIFF scan chunk_$i.$s.tsv"; }; done
      for s in tracts power; do n=$((n + 1)); cmp -s $R/regression/conversion/sites/chunk_$i.$s.tsv $R/published_sites_lambda01/out/chunk_$i.$s.tsv || { d=$((d + 1)); echo "DIFF sites chunk_$i.$s.tsv"; }; done; done
    echo "conversion chunks: $d of $n files differ from the published chunks -> $([ $d -eq 0 ] && echo IDENTICAL || echo DIFFERENT)"; fi
  for A in $R/regression/conversion/agg $R/regression/published_chunks/agg; do [ -d $A ] || continue
    for f in all.arm.tsv all.community.tsv all.tracts.tsv all.loci.tsv all.flagger.tsv; do cmp -s $A/$f $P/conversion/all/agg/$f && echo "$A/$f: IDENTICAL" || echo "$A/$f: DIFFERENT"; done
    for f in sites.events.tsv sites.loci.tsv sites.community.tsv; do cmp -s $A/$f $R/published_sites_lambda01/agg/$f && echo "$A/$f: IDENTICAL" || echo "$A/$f: DIFFERENT"; done
    for f in sites.sig.as_tracts.tsv sites.sig.flagger.tsv; do cmp -s $A/$f $P/conversion/sites/$f && echo "$A/$f: IDENTICAL" || echo "$A/$f: DIFFERENT"; done
    cmp -s $A/null.summary.tsv $R/data/sites_check_cluster_null.summary.tsv && echo "$A/null.summary.tsv: IDENTICAL" || echo "$A/null.summary.tsv: DIFFERENT"
  done
} > regression.txt 2>&1
cat regression.txt; grep -q "DIFFERENT" regression.txt && { log "regression has differences"; bad=1; }
paste <(cut -f1,2 numbers.regression.tsv) <(cut -f2 numbers.final.tsv) > numbers.regression_vs_final.tsv
find $R/regression $R/final -type f \( -name '*.json' -o -name 'all.*.tsv' -o -name 'sites.*.tsv' -o -name 'null.*' -o -name 'telomere_length_by_end.*' -o -name 'partition_conv.tsv' -o -name 'duplicon_monophyly.tsv' \) | sort | xargs md5sum > md5.txt
log "report in $R/report: $(ls | tr '\n' ' ')"; exit $bad
