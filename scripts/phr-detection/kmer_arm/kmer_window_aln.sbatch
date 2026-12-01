#!/bin/bash
#SBATCH -J winaln
#SBATCH -p allnodes
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 02:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%j.log
# usage: sbatch kmer_window_aln.sbatch WINDOWS.tsv OUT.tsv   (kmer_window_aln.py on the 500 kb all-vs-all PAFs, k500/ref.names)
set -euxo pipefail
date; hostname
/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3 /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/kmer_window_aln.py $1 /moosefs/guarracino/HPRCv2/PHR_III/all-vs-all.1Mb.p95 $2 /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/k500/ref.names
date
