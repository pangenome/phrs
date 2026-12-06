#!/bin/bash
# Local: a repository-like root for scripts/hic/similarity_contact_numbers.py REPO_ROOT, so that the numbers come from one
# rerun of the simulation chain without touching the repository. ROOT/paper_prep/_brainstorming/{sim_hic_null,
# similarity_contact_sources} = the run's numbers_files (copied from the cluster); everything the chain does not make is a
# symlink to the repository: scripts/, data/, paper_prep/_brainstorming/{matched_sd_control,clean28_contact}. For the final
# PHR set two of those repository files are PHR-set specific and can be replaced: HG002_PHR_BED (default
# matched_sd_control/hg002_phr_regions.bed = the paper hg002_subtelomeric_regions.bed) and SEQLEVEL_PORec20 (default
# data/human_HG002_porec_20000bp_seqlevel.tsv). The numbers land in ROOT/paper_prep/manuscript_revision/.
# usage: [HG002_PHR_BED=F] [SEQLEVEL_PORec20=F] bash make_numbers_root.sh NUMBERS_FILES_DIR ROOT REPO NUMBERS_PY
set -euxo pipefail
NF=$1; ROOT=$2; REPO=$3; NPY=$4
[ -e $ROOT ] && { echo "ERROR $ROOT exists"; exit 1; }
for d in $NF/sim_hic_null $NF/similarity_contact_sources $REPO/scripts $REPO/data $REPO/paper_prep/_brainstorming/matched_sd_control $REPO/paper_prep/_brainstorming/clean28_contact; do [ -d $d ] || { echo "ERROR missing $d"; exit 1; }; done
B=$ROOT/paper_prep/_brainstorming; mkdir -p $B $ROOT/paper_prep/manuscript_revision $ROOT/data
cp -r $NF/sim_hic_null $NF/similarity_contact_sources $B/
ln -s $REPO/scripts $ROOT/scripts; ln -s $REPO/paper_prep/_brainstorming/clean28_contact $B/
SQ=${SEQLEVEL_PORec20:-$REPO/data/human_HG002_porec_20000bp_seqlevel.tsv}; HB=${HG002_PHR_BED:-$REPO/paper_prep/_brainstorming/matched_sd_control/hg002_phr_regions.bed}
for f in $REPO/data/*; do [ $(basename $f) = human_HG002_porec_20000bp_seqlevel.tsv ] || ln -s $f $ROOT/data/; done; cp $SQ $ROOT/data/human_HG002_porec_20000bp_seqlevel.tsv
mkdir -p $B/matched_sd_control; for f in $REPO/paper_prep/_brainstorming/matched_sd_control/*; do [ $(basename $f) = hg002_phr_regions.bed ] || ln -s $f $B/matched_sd_control/; done; cp $HB $B/matched_sd_control/hg002_phr_regions.bed
echo "[$(date -Is)] root $ROOT: $(find $B/sim_hic_null $B/similarity_contact_sources -type f | wc -l) run files; hg002_phr_regions.bed md5 $(md5sum < $B/matched_sd_control/hg002_phr_regions.bed | cut -c1-32); seqlevel md5 $(md5sum < $ROOT/data/human_HG002_porec_20000bp_seqlevel.tsv | cut -c1-32)"
python3 $NPY $ROOT
