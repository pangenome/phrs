#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 1:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J sitediag
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/sitediag.%j.log
# Why a family_sites.py site has no exact hit: release context of SM CONTIG:START-END (0-based, end excluded) with flanks 100, 50, 20 bp,
# mapped to each relative's released diploid; prints query, length, start, end, target, target start, NM of the best records (no sequence).
# usage: sbatch site_ctx_diag.sbatch V SM CONTIG START END REL[,REL]
set -euxo pipefail
V=$1; SM=$2; C=$3; A=$4; E=$5; RL=$6; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; MM=$D/scripts_tmp/minimap2-2.31/minimap2
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/sitediag.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
for F in 100 50 20; do $S faidx norm_$V/$SM#${C:7:1}.fa.gz "$C:$((A - F + 1))-$((E + F))" | sed "s/^>.*/>rel$F/"; done > $W/q.fa
for R in ${RL//,/ }; do echo "== $R"; $MM -c --eqx -N 200 -p 0.5 -t 4 g1/mmi/$V/$R.hifi.mmi $W/q.fa | awk '{for (i = 13; i <= NF; i++) if ($i ~ /^NM:i:/) nm = substr($i, 6); print $1, $2, $3, $4, $6, $8, nm}' | sort -k1,1 -k7,7n | awk '++n[$1] <= 4'; done
