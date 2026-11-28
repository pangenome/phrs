#!/bin/bash
#SBATCH -p allnodes
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 4:00:00
# sequence_hic_correlation.py with the paper's similarity and PHR FASTA index on one sample and matrix, compared with
# a committed per-pair table (provenance check of a figure input).
# usage: sbatch seqlevel_regression.sbatch MCOOL RESOLUTION SAMPLE HAP_MAP REFERENCE_TSV OUT_PREFIX
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
MC=$1; R=$2; SM=$3; HM=$4; REF=$5; O=$6
B=/moosefs/guarracino/HPRCv2; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; SEQ=$B/scripts/community/sequence_hic_correlation.py
echo "[$(date -Is)] host $(hostname); script $SEQ md5 $(md5sum < $SEQ | cut -c1-32) mtime $(stat -c %y $SEQ)"
$PY $SEQ --similarity $B/PHR_III/pggb/hprcv2.1Mb.telo_trimmed.p95.id95/hprcv2.1Mb.telo_trimmed.p95.id95.fa.gz.6e0e250.11fba48.645f51d.smooth.final.similarity.tsv.gz \
  --fai $B/PHR_III/hprcv2.1Mb.telo_trimmed.p95.id95.fa.gz.fai --matrix $MC --resolution $R --organism human --sample $SM --hap-map "$HM" --output-prefix $O
echo "[$(date -Is)] rows: new $(wc -l < ${O}_seqlevel.tsv), reference $(wc -l < $REF)"
if cmp ${O}_seqlevel.tsv $REF; then echo "identical to $REF"; else echo "differs from $REF"; fi
