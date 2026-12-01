#!/bin/bash
#SBATCH -J gridtest
#SBATCH -p allnodes
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 01:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%j.log
# usage: sbatch kmer_grid_test.sbatch WINALN.tsv N SEED OUT.tsv   (kmer_grid_test.py on the 500 kb flanks and PAFs)
set -euxo pipefail
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/zpvpvr4lmqlsb07lcapwjjh4ybp1cba6-mash-2.1/bin:$PATH
date; hostname
/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3 /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/kmer_grid_test.py $1 /moosefs/guarracino/HPRCv2/PHR_III/all-vs-all.1Mb.p95 /moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz $2 $3 $4
date
