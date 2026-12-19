#!/bin/bash
#SBATCH -J proofalign
#SBATCH -p workers
#SBATCH --exclude=octopus07
#SBATCH -c 32
#SBATCH --mem=64G
#SBATCH -t 04:00:00
# Donor test for the TUBB8 conversion cases (paper paragraph "Gene conversion"): align three reference segments of the
# maternal HG03239 10p window and the maternal HG01884 18p window against ALL 18,794 final flanks with minimap2 2.30
# (-x asm20 -c --eqx --cs, secondary alignments kept), one PAF per segment. The flank is the query, the segment the target,
# so every homologous copy in every flank is one record (several per flank where a flank holds several copies).
# usage: sbatch -o OUT/logs/proof_align.%j.log proof_tubb8_align.sbatch
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; O=$P/conversion/proof_tubb8
SAM=/gnu/store/02z0lccy5klz70a7z2d5fdaaljp3w3jz-samtools-1.19/bin/samtools; MM=$O/bin/minimap2
W=/scratch/guarracino/tmp/phrs/proof_tubb8.align.$SLURM_JOB_ID; mkdir -p "$W" "$O/paf"; trap 'rm -rf "$W"' EXIT
echo "[$(date -Is)] start host $(hostname) job $SLURM_JOB_ID cpus $SLURM_CPUS_PER_TASK"; df -h /scratch | tail -1
$SAM --version | head -1; $MM --version; md5sum $MM "$O"/ref/*.fa $P/pggb_final33/keep18794.txt $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai
[ "$(wc -l < $P/pggb_final33/keep18794.txt)" -eq 18794 ]
echo "[$(date -Is)] extracting the 18,794 final flanks"
$SAM faidx $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz -r $P/pggb_final33/keep18794.txt > $W/flanks.fa
n=$(grep -c '^>' $W/flanks.fa); echo "[$(date -Is)] flanks extracted $n, bytes $(stat -c %s $W/flanks.fa)"; [ "$n" -eq 18794 ]
for r in A_long A_tract B_long; do
  out=$O/paf/$r.paf.gz; [ ! -e "$out" ]
  echo "[$(date -Is)] minimap2 $r: target $O/ref/ref_$r.fa"
  $MM -x asm20 -c --eqx --cs --secondary=yes -N 200 -p 0.3 -t $SLURM_CPUS_PER_TASK $O/ref/ref_$r.fa $W/flanks.fa 2> $W/$r.mm.err | gzip -6 > $W/$r.paf.gz
  tail -5 $W/$r.mm.err; cp $W/$r.paf.gz "$out"
  echo "[$(date -Is)] $r: $(zcat $out | wc -l) records, $(zcat $out | cut -f1 | sort -u | wc -l) flanks with a record, md5 $(md5sum < $out)"
done
echo "[$(date -Is)] done"
