#!/bin/bash
#SBATCH -J pedmain -c 32 --mem=200G -t 1-00:00:00 -p tux -x tux07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/logs/main_implant.%x.%j.log
# Known-answer test of the scan of the paper (whole chromosomes, FastGA, 10:10 filter, 2 kb windows, runs) on the children with planted
# exchanges of implant.py, the same children as in the test of the second scan. The contigs with a planted stretch are aligned again,
# the other contigs keep the alignments of the paper, then the published steps run on the whole child.
# usage: [ENDS=1 IDIR=implants_ends] sbatch main_implant.sbatch TRANSMISSION LENGTH N SEED SCRIPT_DIR
#   N=0: control, the child without planted stretches, its five acrocentric contigs aligned again, must give the runs of the paper
set -euxo pipefail
V=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132; S=$5; PUB=$V/wholecmp/scoring/ani_n10_whole/own; IDIR=${IDIR:-implants}
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; ST=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
export MM=/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2 TMPD=/scratch/guarracino/tmp/phrs/mainimp.$SLURM_JOB_ID; mkdir -p $TMPD/new $TMPD/all $TMPD/f10
trap 'rc=$?; rm -r $TMPD; echo "exit status $rc"' EXIT
log () { echo "[$(date -Is)] $*"; }
declare -A C=([pat]=PAN027pat_vs_PAN011_joint [mat]=PAN027mat_vs_PAN010_joint [kid]=PAN028mat_vs_PAN027_joint) K=([pat]=8 [mat]=4 [kid]=8)
T=$1; L=$2; N=$3; CID=${C[$T]}; RAW=$V/whole_$T/raw_paf/$CID.frequency32.piece300000000.batches${K[$T]}.paf.gz; TAG=$T.$L.n$N.s$4; O=$V/wholecmp/main_$IDIR/$TAG
[ ! -e $O ] || { echo "ERROR $O exists"; exit 1; }
log "host $(hostname) $TAG $CID raw $RAW out $O; scratch $(df -h /scratch | tail -1)"; md5sum $S/*
cd $V; $PY $S/implant.py $T $L $N $4 $TMPD/implanted.fa $TMPD/truth.tsv
[ $N = 0 ] || cmp <(cut -f1-8 $TMPD/truth.tsv) wholecmp/direct/$IDIR/$T.$L.s$4.truth.tsv   # the same planted child as for the second scan
if [ $N = 0 ]; then cut -f1 $TMPD/implanted.fa.fai; else awk -F'\t' 'NR == FNR {c[$1] = 1; next} {n = split($1, a, "#"); if (a[n] in c) print $1}' $TMPD/truth.tsv $TMPD/implanted.fa.fai; fi > $TMPD/names.txt
log "contigs aligned again: $(tr '\n' ' ' < $TMPD/names.txt)"
$ST faidx -r $TMPD/names.txt $TMPD/implanted.fa > $TMPD/new/$CID.query.fa; $ST faidx $TMPD/new/$CID.query.fa
cut -f1 inputs/$CID.query.fa.fai | grep -vxFf $TMPD/names.txt > $TMPD/old.txt
{ $ST faidx -r $TMPD/old.txt inputs/$CID.query.fa; cat $TMPD/new/$CID.query.fa; } > $TMPD/all/$CID.query.fa; $ST faidx $TMPD/all/$CID.query.fa
for d in new all; do ln -s $V/inputs/$CID.target.fa $V/inputs/$CID.target.fa.fai $TMPD/$d/; done
bash $V/scripts/fig5_align_chunk.sbatch --cid $CID --in $TMPD/new --out $TMPD/al --freq 32 --piece 300000000
{ zcat $RAW | awk -F'\t' 'NR == FNR {c[$1] = 1; next} !($1 in c)' $TMPD/names.txt -; zcat $TMPD/al/raw_paf/$CID.frequency32.piece300000000.paf.gz; } | /usr/bin/pigz -p 16 > $TMPD/raw.paf.gz
log "alignments of the paper kept for $(wc -l < $TMPD/old.txt) contigs; records per contig aligned again: paper $(zcat $RAW | cut -f1 | grep -xFf $TMPD/names.txt | sort | uniq -c | tr '\n' ' '), now $(zcat $TMPD/al/raw_paf/$CID.frequency32.piece300000000.paf.gz | cut -f1 | sort | uniq -c | tr '\n' ' ')"
bash $V/scripts/fig5_similarity_s.sbatch $CID $TMPD/all $TMPD/raw.paf.gz $TMPD/f10 ani /home/erikg/.cargo/bin/sweepga "''" 10
ln -s $CID.10to10.paf.gz $TMPD/f10/filtered_paf/$CID.18to18.paf.gz   # name read by cenfix_sim.sbatch
awk -F'\t' -v OFS='\t' 'NR == FNR {if (FNR > 1) {n++; q[n] = $1; s[n] = $2; d[n] = $9}; next} {x = 0; for (i = 1; i <= n; i++) if (q[i] == $1 && s[i] < $2) x += d[i]; $2 += x; $3 += x; print}' $TMPD/truth.tsv $V/cenfix/masks/$T.own_cen.bed > $TMPD/cen.bed
diff $V/cenfix/masks/$T.own_cen.bed $TMPD/cen.bed || [ $? -eq 1 ]
bash $V/cenfix/scripts/cenfix_sim.sbatch $CID $TMPD/all $TMPD/f10 $TMPD/cen.bed $TMPD/own
sed 's/parents\[4\]/parents[1]/' $PUB/scripts/fig5_ribbon_plotter.py > $TMPD/plotter.py; export FIG5_PLOTTER=$TMPD/plotter.py
bash $PUB/scripts/fig5_runs.sh $TMPD/own/outputs/$CID.class_winners.impg_similarity.tsv.gz $CID $TMPD/all $TMPD/runs
mkdir -p $O; cp $TMPD/truth.tsv $TMPD/names.txt $TMPD/runs/$CID.whole_genome_ribbon_runs.tsv $O/
$PY $S/main_implant_eval.py $TMPD/truth.tsv $O/$CID.whole_genome_ribbon_runs.tsv $PUB/runs/$T/$CID.whole_genome_ribbon_runs.tsv $L
log "scratch used $(du -sh $TMPD | cut -f1) DONE $TAG"
