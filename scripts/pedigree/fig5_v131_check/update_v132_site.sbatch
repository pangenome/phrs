#!/bin/bash
#SBATCH -J v132site -c 8 --mem=32G -t 6:00:00 --exclude=octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/update_v132_site.%j.log
# Put the PAN028#2 chr18 site fix (v132_work/round5, user 2026-12-16) into release_v1.3.2, as make_v132_package.sh builds it:
# assemblies/PAN028#2.fa.gz (+fai, gzi; content = round5 FASTA by md5), its manifest.tsv row, vcf/ and chain/ of PAN028 hap2
# (v132_work/release_vcf_r5), for_collaborators/ VCF and chain on the downloaded contig names with the consensus check of the downloaded
# v1.3.1 file against the new assembly (M5 per contig) and its v132_M5.tsv rows, changes/ (v132_work/ledger_r5), and the v1.3.2 bp of
# PAN028 hap2 in tables/assembly_summary.tsv. QV tables unchanged (Merqury v132r5 and site_kmers_sources: same error k-mers).
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; P=release_v1.3.2; SM=PAN028; h=2; H=$SM#$h; F=v132_work/round5/$H.fa
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; B=/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools
BG=/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip; log(){ echo "[$(date -Is)] $*"; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/v132site.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "start on $(hostname), work $W"
A=$W/$H.fa.gz; $BG -@ 8 -i -c $F > $A; $S faidx $A
[ "$(zcat $A | md5sum | cut -c1-32)" = "$(md5sum < $F | cut -c1-32)" ] || { echo "ERROR $A content differs from $F"; exit 1; }; cmp <(cut -f1,2 $A.fai) <(cut -f1,2 $F.fai)
for x in "" .fai .gzi; do cp $A$x $P/assemblies/$H.fa.gz$x; done; [ "$(md5sum < $P/assemblies/$H.fa.gz)" = "$(md5sum < $A)" ]
row=$(printf "v1.3.2\t%s\t%s\t%s\t%s\t%s\t%s\t%s" $SM $h assemblies/$H.fa.gz $(stat -c %s $A) $(wc -l < $A.fai) $(python3 -c 'import sys; print(sum(int(l.split("\t")[1]) for l in open(sys.argv[1])))' $A.fai) $(md5sum < $A | cut -d' ' -f1))
awk -F'\t' -v OFS='\t' -v r="$row" '$1 == "v1.3.2" && $2 == "PAN028" && $3 == "2" {print r; n++; next} {print} END {if (n != 1) exit 1}' $P/manifest.tsv > $W/manifest.tsv; cp $W/manifest.tsv $P/manifest.tsv
log "assembly and manifest: $row"
bp=$(python3 -c 'import sys; print(sum(int(l.split("\t")[1]) for l in open(sys.argv[1])))' $A.fai); awk -F'\t' -v OFS='\t' -v b=$bp '$1 == "PAN028" && $2 == "2" && $3 == "v1.3.2" {$5 = b; n++} {print} END {if (n != 1) exit 1}' $P/tables/assembly_summary.tsv > $W/as.tsv
diff $P/tables/assembly_summary.tsv $W/as.tsv || [ $? = 1 ]; cp $W/as.tsv $P/tables/assembly_summary.tsv
V=v132_work/release_vcf_r5/$H.v1.3.1_to_v1.3.2; for x in vcf.gz vcf.gz.csi; do cp $V.$x $P/vcf/$SM.hap$h.v1.3.1_to_v1.3.2.$x; done; cp $V.chain $P/chain/$SM.hap$h.v1.3.1_to_v1.3.2.chain
log "vcf $($B view -H $P/vcf/$SM.hap$h.v1.3.1_to_v1.3.2.vcf.gz | wc -l) records, chain copied"
O=$P/for_collaborators; RAW=assemblies/${SM}_hap$h.v1.3.1.raw.fa.gz; N=norm_v131/$H.fa.gz; X=$W/${SM}_hap$h.v1.3.1_to_v1.3.2
paste <(cut -f1,2 $N.fai) <(cut -f1,2 $RAW.fai) | awk -F'\t' '$2 != $4 {print "ERROR length " $0 > "/dev/stderr"; exit 1} {print $1 "\t" $3}' > $W/map.tsv
$B annotate --rename-chrs $W/map.tsv -Oz -o $X.vcf.gz $P/vcf/$SM.hap$h.v1.3.1_to_v1.3.2.vcf.gz; $B index $X.vcf.gz
[ "$($B view -H $P/vcf/$SM.hap$h.v1.3.1_to_v1.3.2.vcf.gz | wc -l)" = "$($B view -H $X.vcf.gz | wc -l)" ]
$B consensus -f $RAW -c $X.chain $X.vcf.gz > $W/out.fa 2> $W/cons.log; cat $W/cons.log
$S dict $W/out.fa | awk -F'\t' '$1 == "@SQ" {print substr($2, 4) "\t" substr($3, 4) "\t" substr($4, 4)}' > $W/out.m5
$S dict $P/assemblies/$H.fa.gz | awk -F'\t' '$1 == "@SQ" {print substr($2, 4) "\t" substr($3, 4) "\t" substr($4, 4)}' > $W/fin.m5
paste <(cut -f2,3 $W/out.m5) <(cut -f2,3 $W/fin.m5) | awk -F'\t' '$1 != $3 || $2 != $4 {bad++} END {print "M5 or length mismatches: " bad + 0; exit bad > 0}'
for x in vcf.gz vcf.gz.csi chain; do cp $X.$x $O/${SM}_hap$h.v1.3.1_to_v1.3.2.$x; done
lab="${SM}_hap$h.v1.3.2 (from ${SM}_hap$h.v1.3.1_to_v1.3.2.vcf.gz)"
awk -F'\t' -v l="$lab" '$1 != l' $O/v132_M5.tsv > $W/m5.tsv; n=$(($(wc -l < $O/v132_M5.tsv) - $(wc -l < $W/m5.tsv))); [ $n = 23 ] || { echo "ERROR removed $n M5 rows, expected 23"; exit 1; }
awk -v f="$lab" 'BEGIN {OFS = "\t"} {print f, $1, $2, $3}' $W/out.m5 >> $W/m5.tsv; head -1 $W/m5.tsv > $W/m5s.tsv; tail -n +2 $W/m5.tsv | sort -s -k1,1 >> $W/m5s.tsv
diff <(cut -f1 $O/v132_M5.tsv | uniq -c) <(cut -f1 $W/m5s.tsv | uniq -c); cp $W/m5s.tsv $O/v132_M5.tsv
log "for_collaborators: consensus of the downloaded v1.3.1 file = new assembly on every contig; v132_M5.tsv rows of ${SM}_hap$h replaced"
for f in tsv structural.tsv summary.tsv; do cp v132_work/ledger_r5/v132.$f $P/changes/changes.$f; done; log "changes: $(($(wc -l < $P/changes/changes.tsv) - 1)) rows"
log "DONE"
