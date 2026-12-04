#!/bin/bash
# Homopolymer run between two flanks (either strand) in the first and last END bp of every contig of the released v1.3.1 assemblies.
# usage: bash asm_run_count.sh LEFT_FLANK BASE RIGHT_FLANK END [FASTA ...]   (default: norm_v131 of the 4 people; run on octopus01)
set -euo pipefail
L=$1; B=$2; R=$3; E=$4; shift 4
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
F=("$@"); [ ${#F[@]} -gt 0 ] || F=(norm_v131/PAN010#1.fa.gz norm_v131/PAN010#2.fa.gz norm_v131/PAN011#1.fa.gz norm_v131/PAN011#2.fa.gz norm_v131/PAN027#1.fa.gz norm_v131/PAN027#2.fa.gz norm_v131/PAN028#1.fa.gz norm_v131/PAN028#2.fa.gz)
for fa in "${F[@]}"; do
  while read -r c n _; do
    for w in "1-$((n < E ? n : E))" "$((n > E ? n - E + 1 : 1))-$n"; do
      $S faidx $fa "$c:$w" | python3 -c "
import re, sys
s = ''.join(l.strip() for l in sys.stdin if not l.startswith('>')).upper(); L, B, R, fa, c, w = sys.argv[1:7]; a = int(w.split('-')[0])
rc = lambda x: x.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
for st, pat in (('+', L + '(' + B + '+)' + R), ('-', rc(R) + '(' + rc(B) + '+)' + rc(L))):
    for m in re.finditer(pat, s): print(f'{fa}\t{c}\t{a + m.start(1)}\t{st}\t{len(m.group(1))}')
" "$L" "$B" "$R" "$fa" "$c" "$w"
    done
  done < $fa.fai
done | sort -u
