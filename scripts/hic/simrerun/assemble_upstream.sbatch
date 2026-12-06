#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 1
#SBATCH -t 01:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Upstream PHR-dependent inputs of the R1-M4 simulation chain for one PHR set (rerun of the chain in a new directory X).
# Input: the contact_stats.sbatch runs on the paper's real matrices in X/upstream/<sample>_<res> (sample HG002, CHM13,
# HG002_porec, HG002_cifi; 50 and 20 kb) and X/upstream/flank_<HG002|CHM13>_50000 (EXTRA=--flanking-kb 100), made with the
# run's PHR_TSV, SIM_TSV, SEQ_COMMS and ARM_DIST. (1) X/analysis/community_based/<res>bp and X/analysis/flanking/50000bp:
# symlinks to those files, the layout of PHR_III/analysis/human that the chain scripts read through SIMA. (2) The PHR and
# flank BEDs copied as X/<s>_phr.bed and X/<s>_flank.bed (as in simhic), and the domains and samtools regions of the HG002
# and CHM13 null simulations: sim_hic_null.py regions PHR_BED FLANK_BED HiC/<S>/chrom.sizes X/<s>_null (default
# --max-s 500000; code.md lines 1508-1509 and 1547). Writes only inside X.
# usage: sbatch assemble_upstream.sbatch X
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
X=$1; HC=/moosefs/guarracino/HPRCv2/PHR_III/HiC; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
log () { echo "[$(date -Is)] $*"; }
m5 () { md5sum < $1 | cut -c1-32; }
log "host $(hostname); X $X; sim_hic_null.py md5 $(m5 $X/sim_hic_null.py)"
for r in 50000 20000; do
  D=$X/analysis/community_based/${r}bp; [ -e $D ] && { echo "ERROR $D exists"; exit 1; }; mkdir -p $D
  for k in HG002 CHM13 HG002_porec HG002_cifi; do
    U=$X/upstream/${k}_$r; n=$(ls $U | wc -l); [ $n -gt 0 ] || { echo "ERROR $U is empty"; exit 1; }
    for f in $U/*; do ln -s $f $D/; done  # ln fails on a name already linked from another sample
    log "$D: $n files linked from $U"
  done
done
F=$X/analysis/flanking/50000bp; [ -e $F ] && { echo "ERROR $F exists"; exit 1; }; mkdir -p $F
A=$X/analysis/community_based/50000bp
for S in HG002 CHM13; do
  s=${S,,}; ln -s $X/upstream/flank_${S}_50000/${s}_subtelomeric_regions.bed $F/
  for f in $X/${s}_phr.bed $X/${s}_flank.bed $X/${s}_null.domains.tsv $X/${s}_null.regions.txt; do [ -e $f ] && { echo "ERROR $f exists"; exit 1; }; done
  cp $A/${s}_subtelomeric_regions.bed $X/${s}_phr.bed; cp $F/${s}_subtelomeric_regions.bed $X/${s}_flank.bed
  $PY $X/sim_hic_null.py regions $X/${s}_phr.bed $X/${s}_flank.bed $HC/$S/chrom.sizes $X/${s}_null
  log "$S: PHR windows $(wc -l < $X/${s}_phr.bed), flank windows $(wc -l < $X/${s}_flank.bed), ends $(( $(wc -l < $X/${s}_null.domains.tsv) - 1 )); md5 phr.bed $(m5 $X/${s}_phr.bed) flank.bed $(m5 $X/${s}_flank.bed) chrom.sizes $(m5 $HC/$S/chrom.sizes) domains $(m5 $X/${s}_null.domains.tsv) regions $(m5 $X/${s}_null.regions.txt)"
done
for s in hg002 chm13 hg002_porec hg002_cifi; do log "$s phr_pair_correlation md5 $(m5 $A/${s}_phr_pair_correlation.tsv); rows $(( $(wc -l < $A/${s}_phr_pair_correlation.tsv) - 1 ))"; done
log "done"
