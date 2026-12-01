#!/bin/bash
#SBATCH -J xptracks
#SBATCH -p allnodes
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 03:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%j.log
# 61 bp arrays of all X and Y p-arm flanks (xp_array61.py), then xp_tracks.py on all 327 Xp flanks -> kmer/xp_tandem/xp.*
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; O=$D/xp_tandem; mkdir -p $O; F=/moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:$PATH; PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
date; hostname
grep -E "_chr[XY]_parm" $F.fai | cut -f1 > $O/xyp.names; grep -c _chrX_parm $O/xyp.names; grep -c _chrY_parm $O/xyp.names
$PY $D/scripts/xp_array61.py $F $O/xyp.names $O/xyp.array61.tsv
grep _chrX_parm $O/xyp.names > $O/xp.targets
$PY $D/scripts/xp_tracks.py $F $O/xyp.array61.tsv /moosefs/guarracino/HPRCv2/PHR_III/all-vs-all.1Mb.p95 $D/../check/out/w500all.f773342.per_window.tsv $D/k500/call/all.tsv $O/xp.targets $O/xp
wc -l $O/xp.*.tsv; date
