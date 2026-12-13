#!/bin/bash
# Runs the README step-2 loop verbatim on the downloaded-equivalent v1.3.1 files and compares length+M5 to v132_M5.tsv.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; O=$D/release_v1.3.2/for_collaborators
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; B=/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools
W=$(mktemp -d /scratch/guarracino/tmp/phrs/readme_test.XXXX); cd $W; echo "[$(date -Is)] start in $W"
for s in PAN010 PAN011 PAN027 PAN028; do for h in 1 2; do
  R=$D/assemblies/${s}_hap${h}.v1.3.1.raw.fa.gz
  for x in "" .fai .gzi; do ln -s $R$x ${s}_hap${h}.polished.v1.3.1.fasta$x; done
  ln -s $O/${s}_hap${h}.v1.3.1_to_v1.3.2.vcf.gz .; ln -s $O/${s}_hap${h}.v1.3.1_to_v1.3.2.vcf.gz.csi .
done; done
bcftools(){ $B "$@"; }
# README loop, verbatim
for s in PAN010 PAN011 PAN027 PAN028
do
  for h in 1 2
  do
    bcftools consensus -f ${s}_hap${h}.polished.v1.3.1.fasta ${s}_hap${h}.v1.3.1_to_v1.3.2.vcf.gz > ${s}_hap${h}.polished.v1.3.2.fasta
  done
done
bad=0
for s in PAN010 PAN011 PAN027 PAN028; do for h in 1 2; do
  $S dict ${s}_hap${h}.polished.v1.3.2.fasta | awk -F'\t' '$1=="@SQ"{print substr($2,4)"\t"substr($3,4)"\t"substr($4,4)}' > a.tsv
  awk -F'\t' -v f="${s}_hap${h}.v1.3.2 (from ${s}_hap${h}.v1.3.1_to_v1.3.2.vcf.gz)" '$1==f{print $2"\t"$3"\t"$4}' $O/v132_M5.tsv > b.tsv
  n=$(wc -l < b.tsv); if cmp -s a.tsv b.tsv && [ $n -gt 0 ]; then echo "[$(date -Is)] ${s}_hap${h}: $n contigs, length and M5 identical"; else echo "[$(date -Is)] ERROR ${s}_hap${h} differs ($n expected)"; bad=$((bad+1)); fi
done; done
rm -r $W; echo "[$(date -Is)] DONE, haplotypes differing: $bad"; exit $bad
