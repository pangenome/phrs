#!/bin/bash
#SBATCH -J mashcomm
#SBATCH -p allnodes
#SBATCH -c 32
#SBATCH --mem=120G
#SBATCH -t 08:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%j.log
# Communities from mash Jaccard instead of pggb + odgi Jaccard. PHR FASTA -> mash sketch (k 21, s 10000, per sequence) -> mash dist -t
# all vs all -> 1 - Jaccard RDS (mash_dist_rds.R, Spearman vs the paper's pggb RDS) -> the paper's commands: detect_communities.R arm and
# sequence level, upgma_arms.R, arm_leiden_seeds.R (N seeds, reference = paper arm Leiden), compare_partitions.py vs the paper.
# usage: sbatch mash_communities.sbatch PHR_FA_GZ OUT_DIR SEEDS [REF_RDS|-]   (- : no sequence-level comparison, e.g. other PHR names)
set -euxo pipefail
FA=$1; O=$2; N=$3; K=21; S=10000; RR=${4:-}
D=/moosefs/guarracino/HPRCv2/PHR_III; KD=$D/flank5mb/kmer
export PATH=/gnu/store/zpvpvr4lmqlsb07lcapwjjh4ybp1cba6-mash-2.1/bin:$PATH
P=/gnu/store/0hfxwjm2jip5i3ydmyy60w44cy466283-profile; export R_LIBS_SITE=$P/site-library; R=$P/bin/Rscript
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
DC=/moosefs/guarracino/HPRCv2/scripts/community/detect_communities.R; CR=$D/similarity_clean
REF_RDS=${RR:-$D/similarity/hprcv2.1Mb.subtelo.dist_matrix.rds}; REF_ARM=$D/similarity/hprcv2.1Mb.subtelo.arm_dist_matrix.tsv
REF_LEI=$D/similarity/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv
log () { echo "[$(date -Is)] $*"; }
W=/scratch/$USER/tmp/phrs/mashcomm.$SLURM_JOB_ID; mkdir -p $W $O; trap 'rm -rf $W' EXIT
log "host $(hostname); FA $FA ($(zcat $FA | grep -c '>') sequences); out $O; k $K s $S; seeds $N; detect_communities.R md5 $(md5sum < $DC | cut -c1-32)"
cp $FA $W/phr.fa.gz
mash sketch -k $K -s $S -i -p 32 -o $W/phr $W/phr.fa.gz; log "sketch done"
mash dist -t -p 32 $W/phr.msh $W/phr.msh > $W/dist.tsv; log "dist done: $(wc -l < $W/dist.tsv) lines, $(du -h $W/dist.tsv | cut -f1)"
$R $KD/mash_dist_rds.R $W/dist.tsv $K $O/dist_matrix.rds $REF_RDS
log "arm-level Leiden"; $R $DC --cached-rds $O/dist_matrix.rds --organism human --level arm --output-prefix $O/arm
$R $KD/mash_dist_rds.R - $K - - $REF_ARM $O/arm.dist_matrix.tsv
log "arm-level UPGMA"; $R $CR/upgma_arms.R $O/arm.dist_matrix.tsv $O/arm-upgma.communities.tsv
log "sequence-level Leiden"; $R $DC --cached-rds $O/dist_matrix.rds --organism human --level sequence --k-nn 50 --k-nn-scan 10,25,50,75,100,125 \
  --resolution-min 0.1 --resolution-max 3.0 --resolution-step 0.1 --output-prefix $O/seq
log "compare with the paper"
$PY $KD/compare_partitions.py $REF_LEI $O/arm.arm-leiden.communities.tsv arm-leiden
log "arm Leiden seeds"
awk -F'\t' 'NR == FNR {if (FNR > 1) m[$1]; next} FNR == 1 || ($1 in m) {print $1 "\t" $2}' $O/arm.dist_matrix.tsv $REF_LEI > $W/ref.tsv
log "paper arms without PHRs in this FASTA (left out of the reference): $(awk -F'\t' 'NR == FNR {if (FNR > 1) m[$1]; next} FNR > 1 && !($1 in m) {printf "%s ", $1}' $O/arm.dist_matrix.tsv $REF_LEI)"
awk -F'\t' 'NR == FNR {a[$1]; next} FNR > 1 && !($1 in a) {print $1 "\textra_" $1}' $W/ref.tsv $O/arm.dist_matrix.tsv > $W/extra.tsv
log "arms outside the paper's 41: $(cut -f1 $W/extra.tsv | tr '\n' ' ')"; cat $W/extra.tsv >> $W/ref.tsv
$R $CR/arm_leiden_seeds.R $O/arm.dist_matrix.tsv $W/ref.tsv $N $O/arm-leiden
ls -la $O; log "done"
