#!/bin/bash
#SBATCH -J uniqbins
#SBATCH -p allnodes
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 12:00:00
# R1-M4 restricted analysis: arm-level contact matrices on uniquely mappable 50 kb bins (unique_bins_contacts.py, mappability
# from the realistic read simulations null_wprof_pk40 and chm13_null_wprof_pk40), the all-bins matrices checked against the
# published ones, then the simple Mantel of contact_controls_r3m3.py --inter (as armcov_partial.sbatch) on both.
# HG002 Pore-C and CiFi use the HG002 Hi-C bins (150 bp Hi-C reads, the shortest of the three assays).
# usage: sbatch unique_bins.sbatch SCRIPTS_AND_DATA_DIR OUT_DIR (new)
set -euxo pipefail
SD=$1; O=$2; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $O
log () { echo "[$(date -Is)] $*"; }
B=/moosefs/guarracino/HPRCv2/PHR_III; HC=$B/HiC; Q=${SIMQ:-$B/simhic}; A=${SIMA:-$B/analysis/human/community_based}/50000bp
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
CALLS=${PHR_TSV:-$SD/all-vs-all.1Mb.p95.id95.len.tsv}; DIST=${ARM_DIST:-$SD/hprcv2.1Mb.subtelo.arm_dist_matrix.tsv}  # PHR calls and arm distances: the environment of the run (contact_stats.sbatch names), else the copies in SD
log "Q $Q; A $A; calls $CALLS ($(md5sum < $CALLS | cut -c1-32)); arm distances $DIST ($(md5sum < $DIST | cut -c1-32))"
log "host $(hostname); script md5 $(md5sum < $SD/unique_bins_contacts.py | cut -c1-32)"
for T in 0.01 0.05; do
$PY $SD/unique_bins_contacts.py --reads $Q/null_wprof_pk40/eval.reads.tsv --pairs $Q/null_wprof_pk40/sim.allValidPairs --res 50000 \
  --max-out $T --max-foreign $T \
  --map HG002_HiC=$HC/HG002/hicpro_output/cool/HG002.mcool:$A/hg002_subtelomeric_regions.bed \
        HG002_PoreC=$HC/HG002/porec_output/porec.mcool:$A/hg002_porec_subtelomeric_regions.bed \
        HG002_CiFi=$HC/HG002/cifi_output/cifi.mcool:$A/hg002_cifi_subtelomeric_regions.bed \
  --check HG002_HiC=$A/hg002_contact_matrix.tsv HG002_PoreC=$A/hg002_porec_contact_matrix.tsv HG002_CiFi=$A/hg002_cifi_contact_matrix.tsv \
  --out $O/hg002.t$T
$PY $SD/unique_bins_contacts.py --reads $Q/chm13_null_wprof_pk40/eval.reads.tsv --pairs $Q/chm13_null_wprof_pk40/sim.allValidPairs --res 50000 \
  --max-out $T --max-foreign $T \
  --map CHM13_HiC=$HC/CHM13/hicpro_output/cool/CHM13.mcool:$A/chm13_subtelomeric_regions.bed \
  --check CHM13_HiC=$A/chm13_contact_matrix.tsv --out $O/chm13.t$T
for v in all unique; do
  C=""
  for nm in CHM13_HiC:chm13 HG002_HiC:hg002 HG002_PoreC:hg002 HG002_CiFi:hg002; do n=${nm%%:*}; g=${nm##*:}
    k=$(awk -F'\t' 'NR > 1 && $5 > 0 {sub(/_(MATERNAL|PATERNAL)/, "", $1); a[$1]} END {print length(a)}' $O/$g.t$T.$n.regions.tsv)
    log "t$T $v $n: arms with unique bp $k"
    if [ $v = unique ] && [ "$k" -lt 4 ]; then log "t$T SKIP Mantel for $n on unique bins: only $k arms keep unique bins"; continue; fi
    C="$C $n=$O/$g.t$T.$n.$v.tsv"
  done
  [ -n "$C" ] || { log "t$T $v: no contact map left for the Mantel"; continue; }
  $PY $SD/contact_controls_r3m3.py --dist $DIST --contact $C --cytobands $SD/chm13v2.0_cytobands_allchrs.bed \
    --calls $CALLS --perm 10000 --inter --out $O/mantel.t$T.$v.tsv > $O/mantel.t$T.$v.txt 2>&1
  log "mantel t$T $v: $(grep -P '\tmantel\tall\t' $O/mantel.t$T.$v.tsv | cut -f1,4,5,6,7 | tr '\n' ' ')"
done
done
cmp <(cut -f1-7 $O/mantel.t0.01.all.tsv) <(cut -f1-7 $SD/contact_controls_r3m3.inter.tsv) && log "mantel.t0.01.all.tsv equals the committed contact_controls_r3m3.inter.tsv (columns 1-7)"
log "done $O"
