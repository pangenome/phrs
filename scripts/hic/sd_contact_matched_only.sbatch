#!/bin/bash
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=octopus07
# R1-M5 follow-up (note response/notes/matched_sd_specificity_result.md): similarity vs contact with the PHR loci
# restricted to the PHR pairs that found a control (sd_contact_correlation.py --phr-matched-only), for the paper's
# matching (caliper 0.5) and a tighter one (caliper 0.25, |SMD| against matched PHR pairs < 0.1 in HG002). Similarity
# from the existing pggb graphs of the caliper 0.5 loci (every caliper 0.25 locus is in them). First a regression
# test: without the option, caliper 0.5, HG002 Pore-C 50 kb must equal the committed summary.
# usage: sbatch sd_contact_matched_only.sbatch IN_DIR (pairs tables and the script) OUT_DIR (new)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
I=$1; O=$2; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $O
log () { echo "[$(date -Is)] $*"; }
M=/moosefs/guarracino/HPRCv2/PHR_III/matched_sd; HC=/moosefs/guarracino/HPRCv2/PHR_III/HiC; Q=/moosefs/guarracino/HPRCv2/PHR_III/simhic
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; SC=/moosefs/guarracino/HPRCv2/scripts/community
declare -A MC=([hg002_hic]=$HC/HG002/hicpro_output/cool/HG002.mcool [hg002_porec]=$HC/HG002/porec_output/porec.mcool
  [hg002_cifi]=$HC/HG002/cifi_output/cifi.mcool [hg002_cifi_mq0]=$Q/rerun_mapq/cifi/mq0/cifi.mcool [hg002_hic_mapq2]=$Q/mapq/HG002.mapq2.mcool
  [chm13_hic]=$HC/CHM13/hicpro_output/cool/CHM13.mcool)
run () { g=$1; c=$2; lab=$3; r=$4; shift 4
  $PY $I/sd_contact_correlation.py $SC $I/${g}_c$c.pairs.tsv $M/${g}_msd_cen_c0.5.loci.pansn.fa.gz.names.tsv $(ls $M/pggb_${g}_cen/*.smooth.final.similarity.tsv.gz) ${MC[${g}_$lab]} $r $O/${g}_c${c}_${lab}_$r "$@"
  log "${g} c$c $lab $r $*: $(tr '\n' ' ' < $O/${g}_c${c}_${lab}_$r.summary.tsv)"; }
run hg002 0.5 porec 50000
cmp $O/hg002_c0.5_porec_50000.summary.tsv $M/contacts/hg002_porec_50000.summary.tsv && log "regression test passed: identical to $M/contacts/hg002_porec_50000.summary.tsv"
mkdir $O/matched_only
for c in 0.5 0.25; do for r in 50000 20000; do
  for lab in porec cifi cifi_mq0 hic hic_mapq2; do O2=$O/matched_only; ( O=$O2; run hg002 $c $lab $r --phr-matched-only ); done
  ( O=$O/matched_only; run chm13 $c hic $r --phr-matched-only )
done; done
log "done: $O"
