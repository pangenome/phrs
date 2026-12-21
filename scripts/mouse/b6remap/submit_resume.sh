#!/bin/bash
# Resubmit the 16 parts of submit_remap.sh that failed on 2026-12-21 (14 on a wrong read-number check, 1 of them after a moosefs read error; 2 on tux05
# without loop devices), check every FASTQ in full, rerun the part-scheme test, and merge each run once its 3 parts, its FASTQ check and the test pass.
set -euxo pipefail
R=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap; Q=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic; K=3; T=$R/resume_jobs.tsv
[ ! -e $T ] || { echo "ERROR $T exists: already submitted"; exit 1; }
ct=$(sbatch --parsable $R/scripts/hicpro_chunk_test.sbatch); echo -e "chunktest\t-\t-\t$ct" | tee $T
while read S SRR N RUN; do
  d=$Q; [ $SRR = SRR12376887 ] && d=$Q/sra_redump_2026-12-18
  fq=$(sbatch --parsable -J fq_$S $R/scripts/fastq_pair_check.sbatch $SRR $N $d/${SRR}_1.fastq.gz $d/${SRR}_2.fastq.gz); echo -e "fastq\t$S\t-\t$fq" | tee -a $T
  dep=afterok:$ct:$fq
  for P in $(seq 1 $K); do
    j=$(tr ',' '\n' <<< "$RUN" | awk -F= -v p=$P '$1 == p {print $2}')
    if [ -z "$j" ]; then j=$(sbatch --parsable -J hp_${S}_p$P $R/scripts/hicpro_part.sbatch $S $SRR $P $K $N $d/${SRR}_1.fastq.gz $d/${SRR}_2.fastq.gz); fi
    echo -e "part\t$S\t$P\t$j" | tee -a $T; dep=$dep:$j
  done
  echo -e "merge\t$S\t-\t$(sbatch --parsable -d $dep -J hm_$S $R/scripts/hicpro_merge.sbatch $S $K)" | tee -a $T
done <<L
leptotene_rep1 SRR12376885 562169655 1=2995850
zygotene_rep1 SRR12376887 679735837 1=2995847,3=2995849
pachytene_rep1 SRR12376889 691238458 none
pachytene_rep2 SRR12376890 726559838 1=2995841
zygotene_rep2 SRR12376888 771263660 1=2995838
leptotene_rep2 SRR12376886 780571465 1=2995835
diplotene_rep2 SRR12376892 834375949 1=2995832
diplotene_rep1 SRR12376891 962267888 1=2995829
L
