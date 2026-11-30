#!/bin/bash
#SBATCH -J break_splits
#SBATCH -p allnodes
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 04:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan/logs/%x.%j.log
# usage: sbatch -w NODE break_loci_reads.sbatch LIST OUT   (python 3.11 and samtools 1.19 from the guix store, CA bundle for python and libcurl)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:$PATH SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt CURL_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
W=/scratch/$USER/tmp/phrs/break_splits.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT; cd $W
date; hostname; samtools --version | head -1
/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3 $D/break_loci_splits.py $D/$1 $W/out.tsv
cp $W/out.tsv $D/$2; md5sum $D/$2; date
