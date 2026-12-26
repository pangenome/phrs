#!/bin/bash
#SBATCH -J mask_b6xy
#SBATCH -p workers
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 24:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# Satellite mask of the 42 trimmed 1 Mb flanks of B6 + X + Y: RepeatMasker 4.2.4 (Dfam 4.0) and rm_to_mask.py with the settings of satmask/mask.sbatch.
# On the 38 flanks of chr1-19 the intervals must equal the published mask of the same sequences.
set -euxo pipefail
date; hostname; M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T; O=$M/b6remap/mask; F=$M/b6remap/phr_1Mb/mouse_subtelo_1Mb_trimmed.fa.gz; [ ! -e $O ]
C=/moosefs/guarracino/condatools; export PATH=$C/repeatmasker/4.2.4/bin:$PATH PYTHONNOUSERSITE=1; H=$C/hicexplorer/3.7.4/bin; RepeatMasker -v
W=/scratch/guarracino/tmp/phrs/mask.$SLURM_JOB_ID; mkdir -p $W/o; trap 'rm -rf $W' EXIT; cd $W; zcat $F > flanks.fa; grep -c ">" flanks.fa
RepeatMasker -pa 4 -species "Mus musculus" -no_is -dir $W/rm flanks.fa > $W/o/repeatmasker.log 2>&1; tail -5 $W/o/repeatmasker.log; cp rm/flanks.fa.out rm/flanks.fa.tbl $W/o/
$H/python3 -s $M/satmask/bin/rm_to_mask.py $W/o/flanks.fa.out flanks.fa $W/o/sat 2> $W/o/rm_to_mask.log; tail -3 $W/o/rm_to_mask.log; cat $W/o/sat.per_flank.tsv
$H/bgzip -l 9 -c $W/o/sat.masked.fa > $W/o/flanks.satmasked.fa.gz; $H/samtools faidx $W/o/flanks.satmasked.fa.gz; rm -f $W/o/sat.masked.fa; cmp <(cut -f1,2 $F.fai) <(cut -f1,2 $W/o/flanks.satmasked.fa.gz.fai)
a='$1 ~ /_PATERNAL$/ && $1 !~ /^chr[XYM]_/'; echo "chr1-19 mask intervals: new $(awk "$a" $W/o/sat.chrom.bed | wc -l), published $(awk "$a" $M/satmask/mask/sat.chrom.bed | wc -l), bp in one only: $(awk "$a" $W/o/sat.chrom.bed | sort | comm -3 - <(awk "$a" $M/satmask/mask/sat.chrom.bed | sort) | awk '{n+=$3-$2} END{print n+0}')"
cp -r $W/o $O.part; mv $O.part $O; ls -la $O; date; echo done
