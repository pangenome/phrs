#!/bin/bash
#SBATCH -J span_scan
#SBATCH -p allnodes
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 2-00:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan/logs/%x.%j.log
# Whole-flank read span scan (flank_span_scan.py) on a node: PROCS python processes (one core each: parsing the CIGARs of long reads is
# CPU bound in python, one process tops out near 0.3 flanks/s whatever the number of threads), THREADS streams per process.
# python 3.11 + numpy 1.26.4 + samtools 1.19 straight from the guix store (no guix daemon on the nodes), CA bundle set for python and samtools libcurl.
# usage: sbatch -w NODE -c CPUS --mem=MEM flank_span_scan.sbatch LIST OUT_TSV PROCS THREADS [ont|hifi] [DONE_TSV]
#   LIST: one flank name per line. DONE_TSV: flanks in it (column 1) are skipped. OUT_TSV: the parts are merged into it at the end;
#   each part is $D/parts/OUT_TSV.i, written one row per flank as soon as it is done (a killed job keeps them).
set -euxo pipefail
LIST=$1; OUT=$2; P=$3; T=$4; PL=${5:-ont}; DONE=${6:-}
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/span_scan
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
export PYTHONPATH=$(ls -d /gnu/store/3kjr470qlch3hb5m6qddgid01fhk6cn8-python-numpy-1.26.4/lib/python3*/site-packages)
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:$PATH
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt CURL_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
W=/scratch/$USER/tmp/phrs/span_scan.$SLURM_JOB_ID; mkdir -p $W $D/parts; trap 'cp $W/proc*.log $D/logs/; rm -rf $W' EXIT
date; hostname; samtools --version | head -1; $PY -c "import numpy; print('numpy', numpy.__version__)"
echo "platform $PL, list $LIST, procs $P, threads $T, out $OUT, done-file ${DONE:-none}"
$PY $D/split_names.py $LIST $P $W/names ${DONE:+$D/$DONE}
pids=()
for i in $(seq 0 $((P - 1))); do
  $PY $D/flank_span_scan.py --flanks $W/names.$i --workdir $W/p$i --jobs $T --platform $PL --out $D/parts/$OUT.$i 2> $W/proc$i.log &
  pids+=($!)
done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
head -1 $D/parts/$OUT.0 > $D/$OUT; for i in $(seq 0 $((P - 1))); do tail -n +2 $D/parts/$OUT.$i >> $D/$OUT; done
echo "merged $(( $(wc -l < $D/$OUT) - 1 )) flanks into $D/$OUT, exit $rc"; md5sum $D/$OUT; date; exit $rc
