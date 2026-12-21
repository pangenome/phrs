#!/bin/bash
#SBATCH -J tract9q
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=60G
#SBATCH -t 12:00:00
#SBATCH -x octopus02,octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/tract_9q/tract9q.%j.log
# The 20 kb tract of the paternal PAN027 chr9q (release v1.3.2, PAN027#2#chr9:136175665-136195664).
# 1. Its per-base divergence from the last 500 kb of chr9q and chr3q of both PAN011 haplotypes, with the aligner of Extended Data Fig. 4d (wfmash -p 95 -F 0.01) and minimap2 2.30 (asm5, asm20).
# 2. Which of the 18,794 final flanks (all arms, 465 haplotypes) carry it: minimap2 2.30 asm20 for all flanks, wfmash for the 9q and 3q flanks.
# Known answers: the tract is identical to PAN011#2 chr9q and absent from the last 3 Mb of PAN011#1 chr9q.
set -euxo pipefail
P=/moosefs/guarracino/HPRCv2/PHR_III; O=$P/tract_9q; A=$P/pedigrees/washu_v131/release_v1.3.2/assemblies; F=$P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
WF=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash; MM=$(ls /moosefs/guarracino/condatools/minimap2/*/bin/minimap2 | tail -1); PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
S=$(ls /gnu/store/*samtools-1.19*/bin/samtools | head -1); date; hostname; $MM --version; $WF --version 2>&1 | head -1; $S --version | sed -n 1p; [ "$($MM --version | cut -c1-4)" = 2.30 ]
W=/scratch/guarracino/tmp/phrs/tract9q.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT; cd $W
$S faidx "$A/PAN027#2.fa.gz" "PAN027#2#chr9:136175665-136195664" > tract.fa; [ $(grep -v '>' tract.fa | tr -d '\n' | wc -c) -eq 20000 ]
for h in 1 2; do for c in chr9 chr3; do L=$(awk -v n="PAN011#$h#$c" '$1 == n {print $2}' "$A/PAN011#$h.fa.gz.fai"); $S faidx "$A/PAN011#$h.fa.gz" "PAN011#$h#$c:$((L-499999))-$L"; done; done > ped.fa
$S faidx ped.fa; $S faidx tract.fa; cut -f1 ped.fa.fai > ped.txt; [ $(wc -l < ped.txt) -eq 4 ]
sort $P/pggb_final33/keep18794.txt > keep.txt; [ $(wc -l < keep.txt) -eq 18794 ]
$S faidx -r keep.txt $F > flanks.fa; $S faidx flanks.fa; [ $(wc -l < flanks.fa.fai) -eq 18794 ]; echo "$(date) flanks written"
{ grep -E '_chr(9|3)_qarm$' keep.txt; } > sel.txt; wc -l sel.txt; $S faidx -r sel.txt flanks.fa > sel.fa; $S faidx sel.fa
$WF -p 95 -F 0.01 -t 16 ped.fa tract.fa > ped.wf.paf; $WF -p 95 -F 0.01 -t 16 sel.fa tract.fa -n 1000 > sel.wf.paf
for x in asm5 asm20; do $MM -t 16 -x $x -c --eqx -N 50 -p 0.1 tract.fa ped.fa > ped.$x.paf; done
$MM -t 16 -x asm20 -c --eqx -N 50 -p 0.1 -K 2G tract.fa flanks.fa > all.asm20.paf; wc -l *.paf; echo "$(date) aligned"
$PY $O/tract_scan.py ped.txt $O/pedigree.tsv wfmash=ped.wf.paf:query asm5=ped.asm5.paf:target asm20=ped.asm20.paf:target
$PY $O/tract_scan.py keep.txt $O/flanks.minimap2.tsv asm20=all.asm20.paf:target; $PY $O/tract_scan.py sel.txt $O/flanks_9q_3q.wfmash.tsv wfmash=sel.wf.paf:query
cat $O/pedigree.tsv; gzip -c all.asm20.paf > $O/all.asm20.paf.gz; gzip -c sel.wf.paf > $O/sel.wf.paf.gz; cp ped.*.paf $O/
$PY - $O/flanks.minimap2.tsv $O/flanks_9q_3q.wfmash.tsv <<'PY'
import pandas as pd, sys
for p in sys.argv[1:]:
    d = pd.read_csv(p, sep="\t"); d["f"] = d.tract_bp_covered / 20000; g = d.groupby("arm")
    s = pd.DataFrame(dict(flanks=g.size(), any_hit=g.records.apply(lambda v: (v > 0).sum()), ge50=g.f.apply(lambda v: (v >= .5).sum()), ge90=g.f.apply(lambda v: (v >= .9).sum()), ge99=g.f.apply(lambda v: (v >= .99).sum())))
    s["median_d_sub_ge90"] = d[d.f >= .9].groupby("arm").d_sub.median(); print(p); print(s[s.any_hit > 0].to_string())
PY
date; echo done
