#!/bin/bash
# FASTA of v1.3.1-patch1 for the 8 haplotypes: bcftools consensus of norm_v131/SAMPLE#H.fa.gz (the released v1.3.1 sequences, contigs SAMPLE#H#chrN)
# with release_v1.3.1-patch1/vcf/SAMPLE.hapH.vcf.gz, bgzip + .fai + .gzi, copied one at a time to release_v1.3.1-patch1/assemblies/ (md5 read back).
# Check per haplotype: contig count, lengths and M5 of every contig, in order, equal the rows SAMPLE_hapH of for_collaborators/patch1_M5.tsv (M5 of the
# consensus of the downloaded release files with the collaborator VCF, same sequences). Then manifest.tsv (version, sample, haplotype, path, bytes, contigs, bp, md5).
# usage: bash patch1_fasta.sh   (lambda01; release_v1.3.1-patch1 already copied to $D/release_v1.3.1-patch1 without assemblies)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; P=$D/release_v1.3.1-patch1; export REF_PATH=/nonexistent/%s
B=/gnu/store/z0030n89k5wdgz9s3lr54rwxnh9gqgzj-bcftools-1.21/bin/bcftools; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
mkdir -p $P/assemblies /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/p1fa.XXXX); log () { echo "[$(date -Is)] $*"; }; log "start $($B --version | head -1)"
printf "version\tsample\thaplotype\tpath\tbytes\tcontigs\tbp\tmd5\n" > $W/manifest.tsv
for SM in PAN010 PAN011 PAN027 PAN028; do for h in 1 2; do
  O=$P/assemblies/$SM#$h.fa.gz; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }; X=$W/$SM#$h.fa.gz
  $B consensus -f norm_v131/$SM#$h.fa.gz $P/vcf/$SM.hap$h.vcf.gz 2> $W/cons.log | taskset -c 64-95 /usr/bin/bgzip -@ 4 > $X; cat $W/cons.log
  $S faidx $X; $S dict $X | awk -F'\t' '$1 == "@SQ" {print substr($2, 4) "\t" substr($3, 4) "\t" substr($4, 4)}' > $W/got.m5
  awk -F'\t' -v f=${SM}_hap$h 'NR > 1 && index($1, f) == 1 {print $3 "\t" $4}' $P/for_collaborators/patch1_M5.tsv > $W/want.m5
  [ $(wc -l < $W/want.m5) = 23 ] || { echo "ERROR $SM hap$h: $(wc -l < $W/want.m5) rows in patch1_M5.tsv"; exit 1; }
  cut -f2,3 $W/got.m5 | cmp - $W/want.m5 || { echo "ERROR $SM hap$h: length or M5 differs from patch1_M5.tsv"; exit 1; }
  m=$(md5sum < $X | cut -c1-32); cp $X $O.part; cp $X.fai $O.fai; cp $X.gzi $O.gzi; m2=$(md5sum < $O.part | cut -c1-32); [ $m = $m2 ] || { echo "ERROR md5 $O"; exit 1; }; mv $O.part $O
  printf "v1.3.1-patch1\t%s\t%s\tassemblies/%s#%s.fa.gz\t%s\t%s\t%s\t%s\n" $SM $h $SM $h $(stat -c %s $O) $(wc -l < $X.fai) $(awk '{s += $2} END {print s}' $X.fai) $m >> $W/manifest.tsv
  log "$SM hap$h: 23 contigs, lengths and M5 equal patch1_M5.tsv, $(stat -c %s $O) bytes, md5 $m"; rm $X $X.fai $X.gzi
done; done
cp $W/manifest.tsv $P/manifest.tsv; cat $P/manifest.tsv; rm -r $W; log DONE
