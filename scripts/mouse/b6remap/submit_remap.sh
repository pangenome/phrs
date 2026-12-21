#!/bin/bash
# Submit the haploid B6 + mhaESC X/Y/M remap of the 8 Zuo 2021 runs: index build, then 3 parts per run (hicpro_part.sbatch) after it.
# Pairs per run from the SRA records (total_spots). SRR12376887 uses the 2026-12-18 redump (both mates, md5 in sra_redump_2026-12-18/).
set -euxo pipefail
R=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap; Q=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic; K=3
ij=$(sbatch --parsable $R/scripts/build_b6xym_index.sbatch); echo "index $ij"
echo "chunk test $(sbatch --parsable -d afterok:$ij $R/scripts/hicpro_chunk_test.sbatch)"
while read S SRR N; do
  d=$Q; [ $SRR = SRR12376887 ] && d=$Q/sra_redump_2026-12-18
  for P in $(seq 1 $K); do
    j=$(sbatch --parsable -d afterok:$ij -J hp_${S}_p$P $R/scripts/hicpro_part.sbatch $S $SRR $P $K $N $d/${SRR}_1.fastq.gz $d/${SRR}_2.fastq.gz); echo -e "$S\t$SRR\t$P\t$j"
  done
done <<L
diplotene_rep1 SRR12376891 962267888
diplotene_rep2 SRR12376892 834375949
leptotene_rep2 SRR12376886 780571465
zygotene_rep2 SRR12376888 771263660
pachytene_rep2 SRR12376890 726559838
pachytene_rep1 SRR12376889 691238458
zygotene_rep1 SRR12376887 679735837
leptotene_rep1 SRR12376885 562169655
L
