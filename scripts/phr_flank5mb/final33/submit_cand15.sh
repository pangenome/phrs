#!/bin/bash
# The 15 non-X/Y-p flanks whose mash all-vs-all PHR ends >= 20 kb past the paper PHR: candidates for the same seed loss; wfmash -F 0.01 as 2925217
set -euxo pipefail
cd /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/xpF
F=/moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
awk -F'\t' 'NR>1 && $16=="True" && $5-$8>=20000 && $2!="chrXp" && $2!="chrYp"{print $1"\t"$2"\t"$8"\t"$5}' ../kmer/kall/run/call.tsv > cand15.tsv
cut -f1 cand15.tsv > targets_cand15.txt; wc -l targets_cand15.txt
sbatch -J cand15F -c 16 -p allnodes -t 01:00:00 --exclude=octopus05,octopus06,octopus07 --array=1-$(wc -l < targets_cand15.txt) ../flank5mb_wfmash_split.sbatch --flanks $F --targets targets_cand15.txt --parts 4 --parallel 4 --out-dir cand15_F001 --extra "-F 0.01"
