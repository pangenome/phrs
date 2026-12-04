#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J polya3
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/polya3.%j.log
# Poly-A at the PAN011 h2 chr9q end_replace junction (CAAGACTCGGTCTC A(n) GAGGAAGGCC): released PAN011 h2 A35, PAN027 h2 A35, corrected PAN011 h2 A34.
# For PAN011, PAN027 (inherited PAN011 h2 chr9q), PAN028 and PAN010 (control, other family): each assembly haplotype's own A count (last 300 kb of chr9),
# then HiFi (BAM) and ONT (CRAM) primary reads aligned to the last 300 kb of chr9 of each haplotype: A-run length in reads with the full context, per haplotype.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
CNT='import re, sys, collections
c = collections.Counter(re.search(r"CAAGACTCGGTCTC(A+)GAGGAAGGCC", l.split("\t")[9] if "\t" in l else l) for l in sys.stdin)
c = collections.Counter(len(m.group(1)) for m in c.elements() if m)
print(" ".join(f"A{k}:{v}" for k, v in sorted(c.items())) or "none")'
for SM in PAN011 PAN027 PAN028 PAN010; do
  R=cram_refs/norm_v131.$SM.fa.gz
  for H in 1 2; do
    C="$SM#$H#chr9"; L=$(awk -v c="$C" '$1 == c {print $2}' $R.fai); G="$C:$((L - 300000))-$L"
    echo "== $G assembly: $($S faidx $R "$G" | grep -v '>' | tr -d '\n' | python3 -c "$CNT")"
    echo "== $G HiFi reads: $(for b in hifi/bam/SRR*.$SM.v131.bam; do $S view -F 0x904 $b "$G"; done | python3 -c "$CNT")"
    echo "== $G ONT reads (homopolymer lengths unreliable): $(for c in ont_full/SRR*.$SM.v131.cram; do $S view -T $R -F 0x904 $c "$G"; done | python3 -c "$CNT")"
  done
done
