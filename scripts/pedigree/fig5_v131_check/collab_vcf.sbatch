#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 4:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J collabvcf
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/collabvcf.%j.log
# The patch1 VCF on the contig names of the released v1.3.1 files (SAMPLE_hapH.polished.v1.3.1.fasta, as downloaded; norm_v131 = same
# sequences, contigs renamed SAMPLE#H#chrN by normalize.sh). Per haplotype: name map from the two .fai (same order, same lengths, else
# ERROR), bcftools annotate --rename-chrs, bcftools consensus of the downloaded file with it (-c chain), samtools dict M5 of the result
# == M5 of release_v1.3.1-patch1/assemblies/SAMPLE#H.fa.gz contig by contig (else ERROR); md5 of the downloaded .fasta (= zcat of raw.fa.gz).
# out: release_v1.3.1-patch1/for_collaborators/ (new dir): SAMPLE_hapH.v1.3.1_to_patch1.vcf.gz(.csi), .chain, input_md5.tsv, patch1_M5.tsv
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; P=$D/release_v1.3.1-patch1; O=$P/for_collaborators
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; B=/gnu/store/z0030n89k5wdgz9s3lr54rwxnh9gqgzj-bcftools-1.21/bin/bcftools
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/collabvcf.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log () { echo "[$(date -Is)] $*"; }; mkdir $O; log "start on $(hostname), out $O"; $B --version | head -1
printf "file\tmd5\n" > $O/input_md5.tsv; printf "file\tcontig\tlength\tM5\n" > $O/patch1_M5.tsv
for SM in PAN010 PAN011 PAN027 PAN028; do for h in 1 2; do
  RAW=assemblies/${SM}_hap$h.v1.3.1.raw.fa.gz; N=norm_v131/$SM#$h.fa.gz; F=$P/assemblies/$SM#$h.fa.gz; V=$P/vcf/$SM.hap$h.vcf.gz; X=$O/${SM}_hap$h.v1.3.1_to_patch1
  paste <(cut -f1,2 $N.fai) <(cut -f1,2 $RAW.fai) | awk -F'\t' '$2 != $4 {print "ERROR length " $0 > "/dev/stderr"; exit 1} {print $1 "\t" $3}' > $W/map.tsv
  log "$SM hap$h: $(wc -l < $W/map.tsv) contigs mapped, lengths equal"
  $B annotate --rename-chrs $W/map.tsv -Oz -o $X.vcf.gz $V; $B index $X.vcf.gz
  [ "$($B view -H $V | wc -l)" = "$($B view -H $X.vcf.gz | wc -l)" ] || { echo "ERROR record count"; exit 1; }
  $B consensus -f $RAW -c $X.chain $X.vcf.gz > $W/out.fa 2> $W/cons.log; cat $W/cons.log
  $S dict $W/out.fa | awk -F'\t' '$1 == "@SQ" {print substr($2, 4) "\t" substr($3, 4) "\t" substr($4, 4)}' > $W/out.m5
  $S dict $F | awk -F'\t' '$1 == "@SQ" {print substr($2, 4) "\t" substr($3, 4) "\t" substr($4, 4)}' > $W/fin.m5
  paste <(cut -f2,3 $W/out.m5) <(cut -f2,3 $W/fin.m5) | awk -F'\t' '$1 != $3 || $2 != $4 {bad++} END {print "M5 or length mismatches: " bad + 0; exit bad > 0}'
  awk -v f=${SM}_hap$h.polished.v1.3.1.fasta 'BEGIN {OFS = "\t"} {print f, $1, $2, $3}' $W/out.m5 | sed "s/polished.v1.3.1.fasta/patch1 (from $(basename $X).vcf.gz)/" >> $O/patch1_M5.tsv
  printf "%s\t%s\n" ${SM}_hap$h.polished.v1.3.1.fasta $(zcat $RAW | md5sum | cut -d' ' -f1) >> $O/input_md5.tsv
  log "$SM hap$h: $($B view -H $X.vcf.gz | wc -l) records, consensus of the downloaded file == patch1 in all contigs"
done; done
ls -la $O; cat $O/input_md5.tsv; log "DONE"
