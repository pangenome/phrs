#!/bin/bash
#SBATCH -J teldup_confirm
#SBATCH -p allnodes
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 04:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/teldup_confirm/%x.%j.log
# usage: sbatch teldup_confirm.sbatch GROUPS_TSV OUT_TSV   (paths relative to flank5mb/kmer/teldup_confirm; there also flank_joins_read_check.tsv and teldup.k500.tsv)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/teldup_confirm; cd $D
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin:$PATH SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt CURL_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
export TMPDIR=/scratch/$USER/tmp/phrs/teldup_confirm.$SLURM_JOB_ID; mkdir -p $TMPDIR; trap 'rm -rf $TMPDIR' EXIT
date; hostname; samtools --version | head -1; minimap2 --version
/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3 $D/teldup_confirm.py $D/$1 $D/flank_joins_read_check.tsv $D/teldup.k500.tsv /moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz $TMPDIR/out.tsv
cp $TMPDIR/out.tsv $D/$2; date
