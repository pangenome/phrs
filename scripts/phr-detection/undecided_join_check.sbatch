#!/bin/bash
#SBATCH -J undjoin
#SBATCH -p allnodes
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan/logs/%x.%j.log
# usage: sbatch undecided_join_check.sbatch GROUPS.tsv OUT.tsv   (undecided_join_check.py on the 500 kb flanks; ONT/HiFi over HTTPS)
set -euxo pipefail
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin:$PATH
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt CURL_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
date; hostname; samtools --version | head -1; minimap2 --version
/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3 /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan/undecided_join_check.py /moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz $1 $2
date
