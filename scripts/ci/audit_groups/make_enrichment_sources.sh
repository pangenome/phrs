#!/usr/bin/env bash
# Copies the two compact sources of the enrichment audit group from octopus01 (read only) into data/audit_sources/enrichment/
# and writes MANIFEST.tsv (file, origin, origin_md5, how). Run from any directory.
set -euxo pipefail
R=/home/guarracino/git/phrs; D=$R/data/audit_sources/enrichment; M=/moosefs/guarracino/HPRCv2/PHR_III
mkdir -p "$D"
# 1. names of the 18,794 flanks of the final PHR call (first column of the calls table, header "seq" kept)
ssh octopus01 "cut -f1 $M/flank5mb/check/out/w500final33.f773342.calls.tsv" | xz -9e > "$D/final_flank_names.tsv.xz"
# 2. exact contributor ledger of the final CHM13 V7 run (job 2997034), copied unchanged
ssh octopus01 "cat $M/matched_sd/ontology_final/out.2997034/v7final/EXACT_TERM_CONTRIBUTORS.tsv.gz" > "$D/EXACT_TERM_CONTRIBUTORS.final.tsv.gz"
# 3. the 37-interval CHM13 PHR BED of the frozen V7 release (the earlier set of the letter), copied unchanged
ssh octopus01 "cat $M/matched_sd/ontology_final/in/chm13.phrs.v7_37intervals.bed" > "$D/chm13.phrs.v7_37intervals.bed"
c=$(ssh octopus01 "md5sum $M/matched_sd/ontology_final/in/chm13.phrs.v7_37intervals.bed" | cut -d' ' -f1)
a=$(ssh octopus01 "md5sum $M/flank5mb/check/out/w500final33.f773342.calls.tsv" | cut -d' ' -f1)
b=$(ssh octopus01 "md5sum $M/matched_sd/ontology_final/out.2997034/v7final/EXACT_TERM_CONTRIBUTORS.tsv.gz" | cut -d' ' -f1)
printf 'file\torigin\torigin_md5\thow\n' > "$D/MANIFEST.tsv"
printf 'final_flank_names.tsv.xz\toctopus01:%s/flank5mb/check/out/w500final33.f773342.calls.tsv\t%s\tssh octopus01 "cut -f1 calls.tsv" | xz -9e\n' "$M" "$a" >> "$D/MANIFEST.tsv"
printf 'EXACT_TERM_CONTRIBUTORS.final.tsv.gz\toctopus01:%s/matched_sd/ontology_final/out.2997034/v7final/EXACT_TERM_CONTRIBUTORS.tsv.gz\t%s\tcopied\n' "$M" "$b" >> "$D/MANIFEST.tsv"
printf 'chm13.phrs.v7_37intervals.bed\toctopus01:%s/matched_sd/ontology_final/in/chm13.phrs.v7_37intervals.bed\t%s\tcopied\n' "$M" "$c" >> "$D/MANIFEST.tsv"
md5sum "$D"/*; ls -l "$D"
