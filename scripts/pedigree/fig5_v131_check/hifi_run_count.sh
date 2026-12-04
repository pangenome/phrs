#!/bin/bash
# Homopolymer run length in HiFi reads between two flanks (either strand), reads overlapping regions of the released v1.3.1 alignments.
# usage: bash hifi_run_count.sh SM REGION[,REGION...] LEFT_FLANK BASE RIGHT_FLANK   (run on octopus01; each read counted once)
set -euo pipefail
SM=$1; R=$2; L=$3; B=$4; RF=$5
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
for b in hifi/bam/*.$SM.v131.bam; do $S view -F 0x904 $b ${R//,/ }; done | python3 -c "
import re, sys, collections
L, B, R = sys.argv[1], sys.argv[2], sys.argv[3]; rc = lambda s: s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
c = collections.Counter(); n = 0; seen = set()
for l in sys.stdin:
    f = l.split('\t')
    if f[0] in seen: continue
    seen.add(f[0]); n += 1; m = re.search(L + '(' + B + '+)' + R, f[9]) or re.search(rc(R) + '(' + rc(B) + '+)' + rc(L), f[9])
    c[(len(m.group(1)) if m else 'no full context', 'MAPQ>=1' if int(f[4]) >= 1 else 'MAPQ0')] += 1
print(f'HiFi reads (primary, unique names) overlapping $R: {n}')
for (k, q), v in sorted(c.items(), key=lambda x: str(x[0])): print(f'{B} run {k}\t{q}\t{v} reads')
" "$L" "$B" "$RF"
