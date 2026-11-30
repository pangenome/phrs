#!/bin/bash
# Extract 9q/3q reads from cross BAMs
set -uo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
# ONT alignments are CRAM 3.1 since 2026-11-30 (the BAMs were removed): -T needs the reference of the CRAM, washu_v131/cram_refs/norm_<v>.<person>.fa.gz (person = the onPANxxx target in the name, else the read owner)
cramref () { local f=${1##*/} p v; [[ $f =~ \.(v11|v131)\.cram$ ]] || { echo "ERROR cramref: no version in $1" >&2; return 1; }; v=${BASH_REMATCH[1]}; if [[ $f =~ on(PAN0[0-9]+) ]]; then p=${BASH_REMATCH[1]}; else p=$(echo $f | cut -d. -f2); fi; echo /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/cram_refs/norm_$v.$p.fa.gz; }
tflag () { case $1 in *.cram) echo -T $(cramref $1);; esac; }
O=check/ont/igv; mkdir -p $O
for v in v11 v131; do
  [ $v = v11 ] && { RS="PAN027#2#chr9:136168001-136188000"; RD="PAN011#2#chr9:133702042-133722041"; } || { RS="PAN027#2#chr9:136175732-136195731"; RD="PAN011#2#chr9:133702516-133722515"; }
  for b in ont/SRR378260*.PAN011.onPAN027.$v.cram; do $S view -F 0x904 $(tflag $b) $b "$RS" | cut -f1-6,10 || echo "ERR $b" >&2; done > $O/dad_on_self.$v.sam
  for b in ont/SRR378260*.PAN027.onPAN011.$v.cram; do $S view -F 0x904 $(tflag $b) $b "$RD" | cut -f1-6,10 || echo "ERR $b" >&2; done > $O/self_on_dad.$v.sam
  echo "$v dad_on_self $(wc -l < $O/dad_on_self.$v.sam) reads, BAMs: $(ls ont/SRR378260*.PAN011.onPAN027.$v.cram | xargs -n1 basename | cut -d. -f1 | tr '\n' ' ')"
  echo "$v self_on_dad $(wc -l < $O/self_on_dad.$v.sam) reads, BAMs: $(ls ont/SRR378260*.PAN027.onPAN011.$v.cram | xargs -n1 basename | cut -d. -f1 | tr '\n' ' ')"
done
ls $O/*.sam
