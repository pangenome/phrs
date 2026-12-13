#!/bin/bash
# ONT chemistry check per run: 2,000 reads (4 x 500 at 10, 35, 60, 85% of the run, the head of a run is not representative), minimap2 2.31
# map-ont to the person's released diploid (g1/mmi/v131/SM.ont.mmi), primary MAPQ >= 20 records: median gap-compressed divergence (de tag)
# and median read mean Phred (from FASTQ qualities). R9.4.1 vs R10.4.1 differ by several-fold in divergence.
# usage: bash ont_chemistry_check.sh RUNS_TSV (run, person, hg, spots) OUT_TSV   (runs on lambda01, writes in /scratch)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; F=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin/fastq-dump
MM=$D/scripts_tmp/minimap2-2.31/minimap2; W=/scratch/$USER/tmp/phrs/ontchem; mkdir -p $W; O=$2
printf 'run\tperson\treads\taligned_mapq20\tmedian_divergence\tmedian_read_q\n' > $O
while IFS=$'\t' read -r run sm hg spots; do
  s=$D/ont_sra/$hg/$run.sra; [ -s $s ] || { echo "ERROR missing $s"; exit 1; }; : > $W/$run.fq
  for p in 10 35 60 85; do a=$((spots * p / 100)); $F -N $a -X $((a + 499)) -Z $s >> $W/$run.fq; done
  n=$(($(wc -l < $W/$run.fq) / 4))
  q=$(awk 'NR % 4 == 0 {s = 0; for (i = 1; i <= length($0); i++) s += 10 ^ (-(ord[substr($0, i, 1)]) / 10); print -10 * log(s / length($0)) / log(10)} BEGIN {for (i = 33; i < 127; i++) ord[sprintf("%c", i)] = i - 33}' $W/$run.fq | sort -g | awk '{a[NR] = $1} END {print a[int((NR + 1) / 2)]}')
  $MM -t 32 -c --secondary=no $D/g1/mmi/v131/$sm.ont.mmi $W/$run.fq 2> $W/$run.mm.log | awk '$12 >= 20 {for (i = 13; i <= NF; i++) if ($i ~ /^de:f:/) print substr($i, 6)}' | sort -g > $W/$run.de
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' $run $sm $n $(wc -l < $W/$run.de) $(awk '{a[NR] = $1} END {print a[int((NR + 1) / 2)]}' $W/$run.de) $q >> $O
  echo "[$(date -Is)] $run $sm done"
done < $1
