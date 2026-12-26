#!/bin/bash
#SBATCH -J rs_shiftw
#SBATCH -c 32
#SBATCH --mem=200G
#SBATCH -t 08:00:00
#SBATCH -p tux
#SBATCH -x tux07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/logs/shift_windows.%x.%j.log
# Do the runs of the scan of the paper depend on where the 2 kb windows start? Same child, same parents, same alignments, but SHIFT unknown bases (N) in front of every contig of the child, so every window starts SHIFT bases earlier in the sequence. SHIFT=0 must give the runs of the paper.
# usage: shift_windows.sbatch TRANSMISSION SHIFT
set -euxo pipefail
V=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132; PUB=$V/wholecmp/scoring/ani_n10_whole/own; T=$1; X=$2
PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3; ST=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; W=/scratch/guarracino/tmp/phrs/shiftw.$SLURM_JOB_ID; mkdir -p $W/all $W/f10; trap 'rc=$?; rm -r $W; echo "exit status $rc"' EXIT
log () { echo "[$(date -Is)] $*"; }
declare -A C=([pat]=PAN027pat_vs_PAN011_joint [mat]=PAN027mat_vs_PAN010_joint [kid]=PAN028mat_vs_PAN027_joint) K=([pat]=8 [mat]=4 [kid]=8)
CID=${C[$T]}; RAW=$V/whole_$T/raw_paf/$CID.frequency32.piece300000000.batches${K[$T]}.paf.gz; O=$V/wholecmp/main_shift/$T.$X; [ ! -e $O ] || { echo "ERROR $O exists"; exit 1; }; log "$(hostname) $T $X $RAW; $(df -h /scratch | tail -1)"
$PY - $V/inputs/$CID.query.fa $W/all/$CID.query.fa $X <<'P'
import sys
n = 0
with open(sys.argv[1], "rb") as f, open(sys.argv[2], "wb") as o:
    buf = []; name = None
    def out():
        global n
        if name: s = b"N" * int(sys.argv[3]) + b"".join(buf); o.write(name + s + b"\n"); n += 1
    for l in f:
        if l[:1] == b">": out(); name = l; buf = []
        else: buf.append(l.rstrip(b"\n"))
    out()
print(n, "contigs", file=sys.stderr)
P
$ST faidx $W/all/$CID.query.fa; ln -s $V/inputs/$CID.target.fa $V/inputs/$CID.target.fa.fai $W/all/
zcat $RAW | awk -F'\t' -v OFS='\t' -v x=$X '{$2 += x; $3 += x; $4 += x; print}' | /usr/bin/pigz -p 16 > $W/raw.paf.gz; log "$(zcat $W/raw.paf.gz | wc -l) records"
bash $V/scripts/fig5_similarity_s.sbatch $CID $W/all $W/raw.paf.gz $W/f10 ani /home/erikg/.cargo/bin/sweepga "''" 10
ln -s $CID.10to10.paf.gz $W/f10/filtered_paf/$CID.18to18.paf.gz   # name read by cenfix_sim.sbatch
awk -F'\t' -v OFS='\t' -v x=$X '{$2 += x; $3 += x; print}' $V/cenfix/masks/$T.own_cen.bed > $W/cen.bed
bash $V/cenfix/scripts/cenfix_sim.sbatch $CID $W/all $W/f10 $W/cen.bed $W/own
sed 's/parents\[4\]/parents[1]/' $PUB/scripts/fig5_ribbon_plotter.py > $W/plotter.py; export FIG5_PLOTTER=$W/plotter.py
bash $PUB/scripts/fig5_runs.sh $W/own/outputs/$CID.class_winners.impg_similarity.tsv.gz $CID $W/all $W/runs
mkdir -p $O; cp $W/runs/$CID.whole_genome_ribbon_runs.tsv $O/; [ $X != 0 ] || cmp $O/$CID.whole_genome_ribbon_runs.tsv $PUB/runs/$T/$CID.whole_genome_ribbon_runs.tsv; log "DONE $T $X"
