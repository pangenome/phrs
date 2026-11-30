#!/bin/bash
#SBATCH -J break_sides
#SBATCH -p allnodes
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan/logs/%x.%j.log
# usage: sbatch --exclude=octopus05,octopus06 break_sides_map.sbatch BREAKS_TSV OUTDIR [SIDE_BP GAP_BP]
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin:$PATH
date; hostname; samtools --version | head -1; minimap2 --version
/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3 /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan/break_sides_map.py $D/$1 $D/$2 ${3:-30000} ${4:-1000}
du -sh $D/$2; date
