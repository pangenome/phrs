#!/usr/bin/env bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 2-00:00:00
#SBATCH --exclude=octopus05,octopus06,octopus11
# BAM -> CRAM (lossless; 2026-11-28 run: version=3.1,archive) for the pedigree read alignments, verified before the CRAM is copied next to the BAM.
# usage: sbatch --array=1-N%K bam_to_cram.sbatch LIST [FMT_OPTS] [test]   (LIST: one BAM path per line, relative to washu_v131)
#   FMT_OPTS: samtools --output-fmt-option list, comma-separated (default version=3.0); 'test': compare only, no copy.
# Reference = the released assembly the BAM was aligned to: norm_v11 or norm_v131 (from .v11./.v131. in the name), person =
# the onPANxxx target if present, else the read owner; both haplotypes concatenated (46 @SQ, names and lengths checked).
# Check: per-record md5 of QNAME FLAG RNAME POS MAPQ CIGAR RNEXT PNEXT TLEN SEQ QUAL and the record count, BAM vs CRAM.
# out: BAM.cram + .crai next to the BAM (the BAM is NOT removed); log line "VERIFIED" or exit 1.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
B=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); [ -n "$B" ]; O=${2:-version=3.0}; MODE=${3:-copy}; cd $D
log () { echo "[$(date '+%F %T')] $*"; }
v=$(echo $B | grep -oE '\.v(11|131)\.bam$' | sed -E 's/\.(v[0-9]+)\.bam/\1/'); p=$(basename $B | grep -oE 'onPAN0[0-9]+' | sed 's/on//' || true)
[ -n "$p" ] || p=$(basename $B | cut -d. -f2)
W=/scratch/$USER/tmp/phrs/cram.$SLURM_JOB_ID.$SLURM_ARRAY_TASK_ID; mkdir -p $W; trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "bam $B ($(stat -c %s $B) bytes), reference norm_$v/$p#1+#2, work $W"
zcat norm_$v/$p#1.fa.gz norm_$v/$p#2.fa.gz > $W/ref.fa; $S faidx $W/ref.fa
cmp <($S view -H $B | awk -F'\t' '/^@SQ/{sub("SN:","",$2); sub("LN:","",$3); print $2"\t"$3}' | sort) <(cut -f1,2 $W/ref.fa.fai | sort)
t0=$(date +%s); $S view -@ 16 -C -T $W/ref.fa $(echo $O | tr ',' '\n' | sed 's/^/--output-fmt-option /') -o $W/out.cram $B; $S index $W/out.cram; log "encode $O: $(( $(date +%s) - t0 )) s"
f () { $S view -@ 8 $1 -T $W/ref.fa | cut -f1-11 | md5sum | cut -d' ' -f1; }
mb=$(f $B); mc=$(f $W/out.cram); nb=$($S view -c -@ 8 $B); nc=$($S view -c -@ 8 -T $W/ref.fa $W/out.cram)
log "records BAM $nb CRAM $nc; md5 BAM $mb CRAM $mc; size BAM $(stat -c %s $B) CRAM $(stat -c %s $W/out.cram)"
[ "$nb" = "$nc" ] && [ "$mb" = "$mc" ]
t1=$(date +%s); $S view -c -@ 8 -T $W/ref.fa $W/out.cram > /dev/null; log "decode count: $(( $(date +%s) - t1 )) s"
[ "$MODE" = test ] && { log "TEST OK $O"; exit 0; }
cp $W/out.cram ${B%.bam}.cram.part; cp $W/out.cram.crai ${B%.bam}.cram.crai; mv ${B%.bam}.cram.part ${B%.bam}.cram
cmp $W/out.cram ${B%.bam}.cram
log "VERIFIED $B -> ${B%.bam}.cram"
