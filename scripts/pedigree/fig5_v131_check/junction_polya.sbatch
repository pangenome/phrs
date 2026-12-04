#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 1:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J polya
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/polya.%j.log
# PAN011 h2 chr9q end_replace junction (v1.3.1 released 133,594,749): poly-A run after CAAGACTCGGTCTC is A35 in the released assembly and in
# PAN027 h2 chr9q, A34 in the corrected assembly. Per HiFi read (whole-genome alignments to the released v1.3.1 diploid, records overlapping
# 133,594,700-133,594,800, no secondary): A-run length between CAAGACTCGGTCTC and GAGGAAGGCC, with MAPQ. Out on stdout of the log.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
for b in hifi/bam/SRR*.PAN011.v131.bam; do $S view -F 0x904 $b 'PAN011#2#chr9:133594700-133594800'; done | python3 -c '
import re, sys, collections
c = collections.Counter(); n = 0
for l in sys.stdin:
    f = l.split("\t"); n += 1; m = re.search(r"CAAGACTCGGTCTC(A+)GAGGAAGGCC", f[9])
    k = len(m.group(1)) if m else "no full context"; c[(k, "MAPQ>=1" if int(f[4]) >= 1 else "MAPQ0")] += 1
print(f"HiFi records overlapping the junction: {n}")
for (k, q), v in sorted(c.items(), key=lambda x: str(x[0])): print(f"A run {k}\t{q}\t{v} reads")
'
