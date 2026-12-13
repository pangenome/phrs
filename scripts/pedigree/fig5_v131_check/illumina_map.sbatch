#!/bin/bash
#SBATCH -p tux
#SBATCH -c 48
#SBATCH --mem=160G
#SBATCH -t 3-00:00:00
#SBATCH --exclude=tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/illmap.%x.%j.log
# The person's Illumina reads to ONE released v1.3.1 haplotype ("all-to-one", HG002 Q100, Hansen et al. Cell 2026 STAR Methods
# "Read alignments" and "Small errors discovered from short-read homozygous calls"): reference = the haplotype + the other haplotype's
# sex chromosome as decoy when it differs (PAN011: chrY on hap1, chrX on hap2) + chrM (CHM13) + EBV (AJ507799.2), so the reads of
# both copies pile on this haplotype. bwa mem 0.7.17-r1188 default parameters (+ read group), samtools fixmate -m, sort, merge of
# the runs, markdup (duplicates marked, kept). Runs: scripts_tmp/short_runs.tsv (sample checked against ENA sample_alias).
# usage: sbatch -J illmap_SM_h illumina_map.sbatch SM H
# out: illumina/ref/SM#H.decoy.fa.gz (+fai, gzi), illumina/cram/SM#H.cram (+crai), illumina/cram/SM#H.{flagstat,markdup,mapq}.txt
set -euxo pipefail
SM=$1; H=$2; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; B=$HOME/.guix-profile/bin/bwa
SRA=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin; O=illumina/cram/$SM#$H.cram; R=illumina/ref/$SM#$H.decoy.fa.gz
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }
mkdir -p illumina/ref illumina/cram /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/illmap.$SM.$H.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log () { echo "[$(date -Is)] $*"; }; T=$SLURM_CPUS_PER_TASK
log "start $SM hap $H on $(hostname), $T threads, $($B 2>&1 | grep Version), samtools $($S --version | head -1), scratch free $(df -h --output=avail /scratch | tail -1)"
O2=$([ $H = 1 ] && echo 2 || echo 1); X1=$(cut -f1 norm_v131/$SM#$H.fa.gz.fai | grep -E '#chr[XY]$'); X2=$(cut -f1 norm_v131/$SM#$O2.fa.gz.fai | grep -E '#chr[XY]$')
{ zcat norm_v131/$SM#$H.fa.gz
  if [ "${X1##*#}" != "${X2##*#}" ]; then $S faidx norm_v131/$SM#$O2.fa.gz $X2 | sed "1s/.*/>decoy#$SM#$O2#${X2##*#}/"; fi
  zcat mito/chm13_chrM.fa.gz | sed '1s/.*/>decoy#chrM/'; sed '1s/.*/>decoy#EBV_AJ507799.2/' mito/EBV_AJ507799.2.fa; } > $W/ref.fa
grep '^>' $W/ref.fa | tr '\n' ' '; echo; [ $(grep -c '^>' $W/ref.fa) -ge 25 ] || { echo "ERROR fewer than 25 sequences in the reference"; exit 1; }
$S faidx $W/ref.fa; log "reference: $(wc -l < $W/ref.fa.fai) sequences, $(awk '{s += $2} END {print s}' $W/ref.fa.fai) bp"
$B index $W/ref.fa 2> $W/index.log; log "bwa index done"
P=""; while IFS=$'\t' read -r srr sm rest; do
  [ "$sm" = "$SM" ] || continue
  cp short/sra/$srr.sra $W/; log "$srr copied $(stat -c %s $W/$srr.sra) bytes"
  $SRA/fastq-dump -Z --split-spot $W/$srr.sra 2> $W/$srr.dump.log | $B mem -p -t $T -R "@RG\tID:$srr\tSM:$SM\tPL:ILLUMINA\tLB:$srr" $W/ref.fa - 2> $W/$srr.bwa.log \
    | $S fixmate -m -@ 4 - - | $S sort -@ 8 -m 3G -T $W/$srr.sort -o $W/$srr.bam -
  cat $W/$srr.dump.log; grep -E "Processed|real time" $W/$srr.bwa.log | tail -2; rm $W/$srr.sra; P="$P $W/$srr.bam"; log "$srr aligned: $($S view -c -@ 8 $W/$srr.bam) records"
done < scripts_tmp/short_runs.tsv
[ -n "$P" ] || { echo "ERROR no run for $SM"; exit 1; }
$S merge -@ 16 -o $W/merged.bam $P; rm $P; $S markdup -@ 16 -s -f $W/markdup.txt $W/merged.bam $W/md.bam 2> $W/markdup.err; cat $W/markdup.txt
$S view -@ 16 -T $W/ref.fa -C -o $W/out.cram $W/md.bam; $S index -@ 16 $W/out.cram
$S flagstat -@ 16 $W/out.cram > $W/flagstat.txt; cat $W/flagstat.txt
$S view -@ 16 -F 0x900 $W/out.cram | awk '{q = $5 >= 60 ? "60" : $5 >= 50 ? "50-59" : $5 >= 20 ? "20-49" : $5 >= 1 ? "1-19" : "0"; n[q]++} END {for (k in n) print k "\t" n[k]}' | sort > $W/mapq.txt
log "primary records by MAPQ:"; cat $W/mapq.txt
$HOME/.guix-profile/bin/bgzip -@ 8 -c $W/ref.fa > $W/ref.fa.gz; $S faidx $W/ref.fa.gz
for f in ref.fa.gz ref.fa.gz.fai ref.fa.gz.gzi; do cp $W/$f $D/${R%.fa.gz}${f#ref}; done
cp $W/out.cram $O.tmp; cp $W/out.cram.crai $O.crai; mv $O.tmp $O; for f in flagstat markdup mapq; do cp $W/$f.txt ${O%.cram}.$f.txt; done
log "DONE $SM hap $H -> $O ($(stat -c %s $O) bytes)"
