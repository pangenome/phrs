#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11,tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/rvshort.%x.%j.log
# One Illumina run: copy short/sra/SRR.sra to node /scratch, fastq-dump --split-spot to stdout, keep the read sequences that hold one of
# the sample's patterns (revert_short_counts.py patterns). out: g1/revert_short/SRR.hits (one read sequence per line).
# usage: sbatch -J rvs_SRR revert_short_hits.sbatch SRR SAMPLE
set -euxo pipefail
SRR=$1; SM=$2; D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=g1/revert_short
SRA=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin
[ -e $O/$SRR.hits ] && { echo "ERROR $O/$SRR.hits exists"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/rvs.$SRR.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log () { echo "[$(date -Is)] $*"; }; log "start $SRR $SM on $(hostname), work $W"
python3 scripts_tmp/revert_short_counts.py patterns $O/contexts.tsv $SM > $W/pats; log "patterns: $(wc -l < $W/pats)"
cp short/sra/$SRR.sra $W/; log "copied $(stat -c %s $W/$SRR.sra) bytes"
$SRA/fastq-dump -Z --split-spot $W/$SRR.sra 2> $W/dump.log | awk 'NR % 4 == 2 {n++; print} END {print n > "/dev/stderr"}' 2> $W/nreads | { LC_ALL=C grep -F -f $W/pats || [ $? -eq 1 ]; } > $W/hits   # grep 1 = no read matched
cat $W/dump.log; log "reads scanned $(cat $W/nreads), reads kept $(wc -l < $W/hits)"
cp $W/hits $O/$SRR.hits.tmp; mv $O/$SRR.hits.tmp $O/$SRR.hits; log "DONE $SRR"
