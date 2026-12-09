#!/bin/bash
#SBATCH -J satmask_rm
#SBATCH -p allnodes
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 24:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/satmask/logs/%x.%j.log
# RepeatMasker (guix repeat-masker, Dfam library shipped with it, species Mus musculus) on the 78 trimmed 1 Mb mouse flanks,
# then rm_to_mask.py: satellite intervals (class Satellite*), hard-masked flank FASTA (bgzip + faidx), chromosome-coordinate BED.
set -euxo pipefail
# Outside Slurm (lambda01): GUIX=guix binary, OUTROOT=output root for gate/mask (default the octopus paths), T=threads (call.sbatch).
date; hostname
G=${GUIX:-/usr/local/bin/guix}; M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T; S=$M/satmask; O=${OUTROOT:-$S}/mask; mkdir -p $O
[ -e $O/mouse_subtelo_1Mb_trimmed.satmasked.fa.gz ] && { echo "ERROR result exists"; exit 1; }
F=$M/subtelo_1Mb/mouse_subtelo_1Mb_trimmed.fa.gz
W=/scratch/guarracino/tmp/phrs/satmask_rm.${SLURM_JOB_ID:-$(hostname -s).$$}; mkdir -p $W; trap 'rm -rf $W' EXIT; cd $W
zcat $F > flanks.fa; grep -c ">" flanks.fa
$G describe 2>&1 | head -3 || true
$G shell repeat-masker -- RepeatMasker -v 2>&1 | head -3
$G shell repeat-masker -- RepeatMasker -pa 4 -species "Mus musculus" -no_is -dir $W/rm flanks.fa > $O/repeatmasker.log 2>&1
tail -5 $O/repeatmasker.log
cp rm/flanks.fa.out rm/flanks.fa.tbl $O/
cat rm/flanks.fa.tbl
$G shell python -- python3 $S/bin/rm_to_mask.py $O/flanks.fa.out flanks.fa $O/sat 2> $O/rm_to_mask.log
tail -3 $O/rm_to_mask.log; cat $O/sat.classes.tsv | head -30
$G shell samtools htslib -- bash -c "bgzip -@ 8 -l 9 -c $O/sat.masked.fa > $O/mouse_subtelo_1Mb_trimmed.satmasked.fa.gz && samtools faidx $O/mouse_subtelo_1Mb_trimmed.satmasked.fa.gz"
rm -f $O/sat.masked.fa
cmp <(cut -f1,2 $F.fai) <(cut -f1,2 $O/mouse_subtelo_1Mb_trimmed.satmasked.fa.gz.fai)
date; echo done
