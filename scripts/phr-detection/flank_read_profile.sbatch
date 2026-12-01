#!/bin/bash
#SBATCH -J read_profile
#SBATCH -p allnodes
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 00:50:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan/logs/%x.%j.log
# usage: sbatch flank_read_profile.sbatch NAMES PLATFORM OUT   (paths relative to span_scan; python 3.11 + numpy and samtools from the guix store)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan; cd $D
export PYTHONPATH=$(ls -d /gnu/store/3kjr470qlch3hb5m6qddgid01fhk6cn8-python-numpy-1.26.4/lib/python3*/site-packages)
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:$PATH SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt CURL_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
W=/scratch/$USER/tmp/phrs/read_profile.$SLURM_JOB_ID; mkdir -p $W; trap 'rm -rf $W' EXIT; cd $W
date; hostname
/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3 $D/flank_read_profile.py $D/$1 $2 $W/out.tsv
cp $W/out.tsv $D/$3; date
