#!/bin/bash
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=octopus07
# Partial Mantel with A/B compartment and Alu/L1 content of each end as extra covariates (Erik's question whether
# homotypic Alu/L1 clustering explains the similarity-contact correlation). (1) hicPCA (HiCExplorer 3.7.4) first
# eigenvector at 100 kb on the paper's CHM13 and HG002 Hi-C matrices; (2) arm_covariates.py per genome; (3)
# contact_controls_r3m3.py on the paper's 50 kb arm contact matrices, first without the new covariates (must equal
# the committed contact_controls_r3m3.{all,inter}.tsv), then with them (--arm-cov).
# usage: sbatch armcov_partial.sbatch SCRIPTS_AND_DATA_DIR OUT_DIR (new)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
SD=$1; O=$2; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $O
log () { echo "[$(date -Is)] $*"; }
B=/moosefs/guarracino/HPRCv2/PHR_III; HC=$B/HiC; Q=${SIMQ:-$B/simhic}; RM=$B/hprc_repeatmasker; A=${SIMA:-$B/analysis/human/community_based}/50000bp
E=/moosefs/guarracino/condatools/hicexplorer/3.7.4/bin; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
CALLS=${PHR_TSV:-$SD/all-vs-all.1Mb.p95.id95.len.tsv}; DIST=${ARM_DIST:-$SD/hprcv2.1Mb.subtelo.arm_dist_matrix.tsv}  # PHR calls and arm distances: the environment of the run (contact_stats.sbatch names), else the copies in SD
REF=${CC_REF_DIR:-$SD}  # regression references contact_controls_r3m3.{all,inter}.tsv (none for a new PHR set)
log "Q $Q; A $A; calls $CALLS ($(md5sum < $CALLS | cut -c1-32)); arm distances $DIST ($(md5sum < $DIST | cut -c1-32)); references $REF"
log "host $(hostname); $($E/hicPCA --version 2>&1)"
for G in CHM13 HG002; do
  if [ -n "${E1DIR:-}" ]; then cp $E1DIR/${G,,}.e1.bedgraph $O/; log "reused $E1DIR/${G,,}.e1.bedgraph"; continue; fi  # E1DIR: eigenvectors of an earlier run
  log "hicPCA $G"
  $E/hicPCA -m $HC/$G/hicpro_output/cool/$G.mcool::/resolutions/100000 -o $O/${G,,}.e1.bedgraph -we 1 -f bedgraph
  log "$G eigenvector: $(wc -l < $O/${G,,}.e1.bedgraph) lines"
done
$PY $SD/arm_covariates.py $Q/chm13_null.domains.tsv $O/chm13.e1.bedgraph $HC/CHM13/CHM13.fa.gz $RM/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed.gz $O/chm13.armcov.tsv --strip 'CHM13#0#'
# CHM13 alu and l1 from the same 12 individuals as HG002, so that both genomes use one covariate source
$PY $SD/arm_covariates.py $Q/chm13_null.domains.tsv $O/chm13.e1.bedgraph $HC/CHM13/CHM13.fa.gz $RM/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed.gz $O/chm13.armcov_rep.tsv --strip 'CHM13#0#' --rep-calls $CALLS --rep-dir $RM --rep-samples HG00097 HG00099 HG00126 HG00128 HG00133 HG00140 HG00146 HG00232 HG00235 HG00253 HG00272 HG00280
zcat $RM/HG002_hap1.RepeatMasker.bed.gz $RM/HG002_hap2.RepeatMasker.bed.gz | gzip -1 > $O/hg002.rmsk.bed.gz
$PY $SD/arm_covariates.py $Q/hg002_null.domains.tsv $O/hg002.e1.bedgraph $HC/HG002/HG002.fa.gz $O/hg002.rmsk.bed.gz $O/hg002.armcov.tsv --rename $HC/HG002/contig_rename.tsv
rm $O/hg002.rmsk.bed.gz
# HG002 alu and l1 from the 500 kb terminal windows of 12 other individuals (the HG002 RepeatMasker L1 hits overlap each other)
$PY $SD/arm_covariates.py $Q/hg002_null.domains.tsv $O/hg002.e1.bedgraph $HC/HG002/HG002.fa.gz $RM/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed.gz $O/hg002.armcov_rep.tsv --rename $HC/HG002/contig_rename.tsv --rep-calls $CALLS --rep-dir $RM --rep-samples HG00097 HG00099 HG00126 HG00128 HG00133 HG00140 HG00146 HG00232 HG00235 HG00253 HG00272 HG00280
C="CHM13_HiC=$A/chm13_contact_matrix.tsv HG002_HiC=$A/hg002_contact_matrix.tsv HG002_PoreC=$A/hg002_porec_contact_matrix.tsv HG002_CiFi=$A/hg002_cifi_contact_matrix.tsv"
V2="CHM13_HiC=$O/chm13.armcov_rep.tsv HG002_HiC=$O/hg002.armcov_rep.tsv HG002_PoreC=$O/hg002.armcov_rep.tsv HG002_CiFi=$O/hg002.armcov_rep.tsv"
V="CHM13_HiC=$O/chm13.armcov.tsv HG002_HiC=$O/hg002.armcov.tsv HG002_PoreC=$O/hg002.armcov.tsv HG002_CiFi=$O/hg002.armcov.tsv"
for m in all inter; do
  X=$([ $m = inter ] && echo --inter || true)
  log "partial Mantel $m, without the new covariates (regression test)"
  $PY $SD/contact_controls_r3m3.py --dist $DIST --contact $C --cytobands $SD/chm13v2.0_cytobands_allchrs.bed --calls $CALLS --perm 10000 $X --out $O/base.$m.tsv > $O/base.$m.txt 2>&1
  if [ -e $REF/contact_controls_r3m3.$m.tsv ]; then cmp $O/base.$m.tsv $REF/contact_controls_r3m3.$m.tsv && log "base.$m.tsv identical to the committed table"
  else log "no reference $REF/contact_controls_r3m3.$m.tsv: regression test not run"; fi
  log "partial Mantel $m, with compartment and Alu/L1"
  $PY $SD/contact_controls_r3m3.py --dist $DIST --contact $C --cytobands $SD/chm13v2.0_cytobands_allchrs.bed --calls $CALLS --perm 10000 $X --arm-cov $V --out $O/armcov.$m.tsv > $O/armcov.$m.txt 2>&1
  cat $O/armcov.$m.txt
  log "partial Mantel $m, with compartment (HG002) and Alu/L1 of the terminal windows of 12 other individuals"
  $PY $SD/contact_controls_r3m3.py --dist $DIST --contact $C --cytobands $SD/chm13v2.0_cytobands_allchrs.bed --calls $CALLS --perm 10000 $X --arm-cov $V2 --out $O/armcov_rep.$m.tsv > $O/armcov_rep.$m.txt 2>&1
  cat $O/armcov_rep.$m.txt
done
log "done: $O"
