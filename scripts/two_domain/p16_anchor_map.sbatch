#!/bin/bash
#SBATCH -J p16anchor
#SBATCH -p allnodes
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 06:00:00
# 16p allele size measured directly: distance from the 16p telomere (start of the telomere-trimmed 5 Mb flank) to unique CHM13
# landmarks. Anchors: POLR3K (chr16:39,992-47,144, the first unique gene in CHM13) and the first 5 kb of LUC7L
# (chr16:182,837-187,836, beyond the alpha-globin cluster, the marker of Wilkie et al. 1991). minimap2 -cx asm5 with the 442 16p
# flanks as queries and the anchors as targets, all hits kept (-N 50).
# usage: sbatch p16_anchor_map.sbatch OUT_DIR
set -euxo pipefail
O=$1; mkdir -p $O
P=/moosefs/guarracino/HPRCv2/PHR_III
export PATH=/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin:$PATH
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
W=/scratch/guarracino/tmp/phrs/p16.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT
echo "[$(date -Is)] host $(hostname); $(minimap2 --version); $($S --version | head -1)"
$S faidx $P/HiC/CHM13/CHM13.fa.gz chr16:39992-47144 chr16:182837-187836 | sed 's/^>chr16:39992-47144/>POLR3K/; s/^>chr16:182837-187836/>LUC7L5p/' > $W/anchors.fa
grep -c '>' $W/anchors.fa
grep '_chr16_parm' $P/flank5mb/hprcv2.telo_5Mb_trimmed.all.fa.gz.fai | cut -f1,2 > $O/flanks16p.tsv
echo "[$(date -Is)] 16p flanks $(wc -l < $O/flanks16p.tsv)"
$S faidx $P/flank5mb/hprcv2.telo_5Mb_trimmed.all.fa.gz -r <(cut -f1 $O/flanks16p.tsv) > $W/flanks16p.fa
minimap2 -cx asm5 -N 50 -t 16 $W/anchors.fa $W/flanks16p.fa > $O/anchor_hits.paf
echo "[$(date -Is)] hits $(wc -l < $O/anchor_hits.paf), flanks with a hit $(cut -f1 $O/anchor_hits.paf | sort -u | wc -l)"
cp $W/anchors.fa $O/
