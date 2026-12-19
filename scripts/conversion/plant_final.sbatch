#!/bin/bash
#SBATCH -J plantF
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 06:00:00
#SBATCH -p allnodes
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Known answer on real data for the tract LENGTH of the 2 kb bin scan (conversion_scan.py), in the final setting.
# Task i takes line i of TASKS (recipient arm, donor arm, index). Steps: stage the final PAFs of the recipient arm (queries
# among the 18,794 final flanks, stage_pafs.sh), plant one tract per length into one real flank (plant_tracts.py), put the
# planted flank in the place of the original in the flank FASTA, realign it with the final command (wfmash -p 95 -F 0.01
# --target-prefix, queries = the 18,794 final flanks in 16 lists, 4 at a time, as flank5mb_wfmash_split.sbatch), scan the
# planted and the original PAF with the final scan (2 kb bins, defaults).
# usage: sbatch --array=1-N%M -o LOG plant_final.sbatch TASKS OUTDIR LENGTHS MAX_INDEL [more plant_tracts.py options, e.g. --min-informative 0]
set -euxo pipefail
TASKS=$1; O=$2; LENGTHS=$3; MAXINDEL=$4; shift 4
read RA DA I < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $TASKS); [ -n "$I" ] || { echo "ERROR no line $SLURM_ARRAY_TASK_ID in $TASKS"; exit 1; }
B=/moosefs/guarracino/HPRCv2/PHR_III; R=$B/final33_reruns; FA=$B/hprcv2.1Mb.telo_500kb_trimmed.fa.gz; KEEP=$B/pggb_final33/keep18794.txt
WF=/moosefs/guarracino/pggb_wfmash023/wfmash/build/bin/wfmash; ST=/gnu/store/02z0lccy5klz70a7z2d5fdaaljp3w3jz-samtools-1.19/bin/samtools
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
export PYTHONPATH=/gnu/store/3kjr470qlch3hb5m6qddgid01fhk6cn8-python-numpy-1.26.4/lib/python3.11/site-packages
log () { echo "[$(date '+%F %T %Z')] $*"; }
N=${RA}_from_${DA}_$I
[ ! -e $O/$N.plants.tsv ] || { log "ERROR $O/$N.plants.tsv exists, never overwrite"; exit 1; }
free=$(df --output=avail -BG /scratch | tail -1 | tr -dc 0-9)
log "host $(hostname), task $SLURM_ARRAY_TASK_ID: recipient $RA, donor $DA, index $I, lengths $LENGTHS, max indel $MAXINDEL, extra options '$*', /scratch free ${free} GB, $($WF --version 2>&1 | head -1), scripts md5 $(md5sum $R/scripts/plant_tracts.py $R/scripts/conversion_scan.py | cut -c1-32 | tr '\n' ' ')"
[ $free -ge 60 ] || { log "ERROR less than 60 GB free on /scratch"; exit 1; }
W=/scratch/guarracino/tmp/final33_reruns/plantF.$SLURM_ARRAY_JOB_ID.$SLURM_ARRAY_TASK_ID; mkdir -p $W/out
trap 'rc=$?; rm -rf $W $W.paf $W.paf.cnt; echo "exit status $rc"' EXIT
grep "_${RA}.paf.gz$" $R/lists/final.list > $W/src.txt; log "$(wc -l < $W/src.txt) final PAFs of $RA"
bash $R/scripts/stage_pafs.sh $W/src.txt $KEEP $W.paf 8
ls $W.paf/*.paf.gz > $W/local.txt
$PY $R/scripts/plant_tracts.py --list $W/local.txt --fasta $FA --recipient-arm $RA --donor-arm $DA --index $I --lengths $LENGTHS \
    --max-indel $MAXINDEL --min-placed 1 --samtools $ST --out $W/out/$N "$@" 2> $W/out/$N.plant.log || { tail -20 $W/out/$N.plant.log; log "ERROR plant_tracts.py failed"; exit 1; }
log "planted: $(tail -1 $W/out/$N.plant.log)"
NAME=$(head -1 $W/out/$N.fa | cut -c2-); ORIG=$W.paf/hprcv2.1Mb.telo_500kb_trimmed.all-vs-$(echo "$NAME" | tr ':@#-' '____').paf.gz
[ -s $ORIG ] || { log "ERROR no staged original PAF $ORIG"; exit 1; }
t0=$(date +%s); zcat $FA | awk -v n=">$NAME" -v f=$W/out/$N.fa '/^>/ {skip = ($0 == n); if (skip) {while ((getline l < f) > 0) print l; r++}} !skip {print} END {if (r != 1) {print "ERROR replaced " r + 0 " records" > "/dev/stderr"; exit 1}}' > $W/all.fa
$ST faidx $W/all.fa; [ $(wc -l < $W/all.fa.fai) -eq $(wc -l < $FA.fai) ] || { log "ERROR sequence count changed"; exit 1; }
log "flank FASTA with the planted flank: $(wc -l < $W/all.fa.fai) sequences, planted length $(awk -v s="$NAME" '$1 == s {print $2}' $W/all.fa.fai), original $(awk -v s="$NAME" '$1 == s {print $2}' $FA.fai), $(( $(date +%s) - t0 )) s"
awk -v w=$W '{print > (w "/q" (NR - 1) % 16 ".txt")}' $KEEP
export WF W NAME; t0=$(date +%s)
seq 0 15 | xargs -P 4 -I{} bash -c 'set -euo pipefail; $WF -p 95 -F 0.01 --target-prefix "$NAME" -A $W/q{}.txt -t 4 $W/all.fa --quiet > $W/q{}.paf 2> $W/q{}.err'
for k in $(seq 0 15); do cat $W/q$k.paf; done | gzip > $W/plant.paf.gz
log "wfmash: $(( $(date +%s) - t0 )) s, $(zcat $W/plant.paf.gz | wc -l) records, original staged PAF $(zcat $ORIG | wc -l) records"
$PY $R/scripts/conversion_scan.py $W/plant.paf.gz --out $W/out/$N.plant.b2000 2> $W/out/$N.plant.scan.log
$PY $R/scripts/conversion_scan.py $ORIG --out $W/out/$N.orig.b2000 2> $W/out/$N.orig.scan.log
log "scan: planted $(( $(wc -l < $W/out/$N.plant.b2000.tracts.tsv) - 1 )) tracts, original $(( $(wc -l < $W/out/$N.orig.b2000.tracts.tsv) - 1 )) tracts"
cp $W/plant.paf.gz $W/out/$N.plant.paf.gz; cp $ORIG $W/out/$N.orig.paf.gz  # kept, so that other scan methods run on the same alignments
mkdir -p $O; cp $W/out/$N.* $O/
log "done: $(ls $O | grep -c "^$N\.") files for $N"
