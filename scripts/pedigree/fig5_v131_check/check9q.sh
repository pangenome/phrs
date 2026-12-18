#!/bin/bash
# chr9q end checks on release v1.3.2: (1) PAN011#2 chr9 last 300 kb v1.3.2 vs v1.3.1-patch1, (2) PAN027#2 chr9 20 kb tract exact on PAN011#2 chr9,
# (3) PAN011#2 chr9 last 62 kb vs PAN011#1 chr1 first 200 kb (the released tail was a copy of it).
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; N=$D/release_v1.3.2/assemblies; P=$D/release_v1.3.1-patch1/assemblies
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; M=/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin/minimap2
W=$(mktemp -d /scratch/guarracino/tmp/phrs/check9q.XXXX); cd $W; echo "[$(date -Is)] start $W"
for v in N P; do eval A=\$$v; L=$(awk '$1=="PAN011#2#chr9"{print $2}' $A/PAN011#2.fa.gz.fai); echo "$v PAN011#2#chr9 length $L"
  $S faidx $A/PAN011#2.fa.gz PAN011#2#chr9:$((L-299999))-$L | grep -v '>' | tr -d '\n' | tr a-z A-Z | md5sum | sed "s/^/$v last300kb md5 /"; done
L=$(awk '$1=="PAN011#2#chr9"{print $2}' $N/PAN011#2.fa.gz.fai)
$S faidx $N/PAN011#2.fa.gz PAN011#2#chr9:$((L-299999))-$L > end300.fa
$S faidx $N/PAN011#2.fa.gz PAN011#2#chr9:$((L-61999))-$L > end62.fa
$S faidx $N/PAN027#2.fa.gz PAN027#2#chr9:136175665-136195664 > tract.fa
$S faidx $N/PAN011#1.fa.gz PAN011#1#chr1:1-200000 > p1.fa
echo "tract vs PAN011#2 chr9 last 300 kb (qname qlen qs qe strand tname tlen ts te match alnlen mapq NM):"
$M -c --eqx -x asm5 end300.fa tract.fa 2>/dev/null | awk '{for(i=13;i<=NF;i++) if($i~/^NM:i:/) nm=$i; print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,nm}'
echo "PAN011#2 chr9 last 62 kb vs PAN011#1 chr1 first 200 kb:"
$M -c -x asm20 p1.fa end62.fa 2>/dev/null | awk '{for(i=13;i<=NF;i++) if($i~/^NM:i:/) nm=$i; print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,nm}' | sort -k10,10nr | head -5
echo "hits: $($M -c -x asm20 p1.fa end62.fa 2>/dev/null | wc -l)"
rm -r $W; echo "[$(date -Is)] DONE"
