#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 24
#SBATCH --mem=60G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07,tux05
# Reads for contact_read_check.py from Hi-C. real: the pairs that HiC-Pro placed in PHRs of two chromosomes (allValidPairs) are taken from the FASTQ files and mapped again with the same bowtie2 and options. sim: pairs of
# sim_hic_null.py (settings of the paper's model, distances of the real pairs), all mapped. With N_PAIR also N_PAIR true contacts for every pair of ends of different arms, and almost no cis pairs.
# With GENOME=1 the simulated cis pairs come from the whole genome, not only from the ends.
# DOMAINS, EXT and PAIRS (environment) give other places than the PHRs: windows, their sequence for the simulation, pairs of windows for the true contacts. With OTHER_CHROMOSOMES=1 pairs between the two copies of a chromosome are left out.
# usage: SCRIPTS=DIR sbatch hic_contact_reads.sbatch CHM13|HG002|another human genome|STAGE_repN(mouse) real OUT_TSV_GZ   |   [GENOME=1] ... CHM13|HG002|STAGE(mouse) sim OUT_TSV_GZ SEED PAIRS_PER_KB [N_PAIR]
set -euxo pipefail
SM=$1; MODE=$2; O=$3; T=${SCRIPTS:?}; X=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33; M=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap
case $SM in
  CHM13|HG*|NA*) H=/moosefs/guarracino/HPRCv2/PHR_III/HiC/$SM; s=${SM,,}; AVP=$H/hicpro_output/hic_results/data/001/001.allValidPairs; FQ=$H/hicpro_input/001/001_R; ID=$H/bowtie2_index; IN=$SM; PF=$X/profiles/${s}_hic_whole.tsv.gz; DI=$X/realdist/dist_$SM.inner.tsv; GF=$H/$SM.fa.gz;;
  *) s=mouse; AVP=$M/hicpro/merged/$SM/$SM.allValidPairs; FQ=/moosefs/guarracino/HPRCv2/data/mouse_T2T/hic; case $SM in leptotene_rep1) u=85;; leptotene_rep2) u=86;; zygotene_rep1) u=87; FQ=$FQ/sra_redump_2026-12-18;; zygotene_rep2) u=88;; pachytene_rep1) u=89;; pachytene_rep2) u=90;; diplotene_rep1) u=91;; diplotene_rep2) u=92;; esac; FQ=$FQ/SRR123768${u:-}_; ID=$M/index_b6xym; IN=mouse_b6xym; PF=${PROFILE:-}; DI=$M/realdist/dist_$SM.inner.tsv; GF=$ID/mouse_b6xym.fa;;
esac
DOM=${DOMAINS:-$X/${s}_null.domains.tsv}; SD=$DOM; SF=${EXT:-$X/${s}_null.ext.fa.gz}; E=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin; SIF=/moosefs/guarracino/sifs/hicpro-latest.simg; date; hostname
[ ! -e $O ]; mkdir -p $(dirname $O) /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/hcr.XXXX); trap 'rm -rf $W' EXIT; A=
if [ $MODE = real ]; then A=$W/avp
  awk -F'\t' -v other=${OTHER_CHROMOSOMES:-0} 'function base(c) {match(c, /^chr[0-9XYM]+/); return substr(c, 1, RLENGTH)} NR == FNR {if (FNR > 1) {n[$2]++; a[$2, n[$2]] = $4; b[$2, n[$2]] = $5}; next} function in_phr(c, x, i) {for (i = 1; i <= n[c]; i++) if (x >= a[c, i] && x < b[c, i]) return 1; return 0} $2 != $5 && (!other || base($2) != base($5)) && in_phr($2, $3) && in_phr($5, $6)' $DOM $AVP > $W/avp; wc -l $W/avp; date
  for r in 1 2; do ls -la $FQ$r.fastq.gz; zcat $FQ$r.fastq.gz | awk -v f=$W/avp 'BEGIN {while ((getline l < f) > 0) {split(l, p, "\t"); N["@" p[1]]}} NR % 4 == 1 {k = ($1 in N)} k' > $W/R$r.fq & P+=($!); done; for p in ${P[@]}; do wait $p; done; wc -l $W/R?.fq; [ $(wc -l < $W/R1.fq) = $(($(wc -l < $W/avp) * 4)) ]
else
  if [ ${GENOME:-0} = 1 ]; then SD=$W/genome.tsv; SF=$W/genome.fa; awk 'BEGIN {OFS = "\t"; print "end", "chrom", "arm", "phr_start", "phr_end", "flank_start", "flank_end", "ext_start", "ext_end"} $2 >= 5000 {print $1, $1, "p", 0, $2, 0, $2, 0, $2}' $GF.fai > $SD; zcat -f $GF | awk 'NR == FNR {n[$1] = $2; next} /^>/ {c = substr($1, 2); if (!(c in n)) exit 1; k = n[c] >= 5000; if (k) print ">" c ":1-" n[c]; next} k' $GF.fai - > $SF; wc -l $SD; fi
  EX=; [ ${6:-0} = 0 ] || { [ -n "${PAIRS:-}" ] && cp $PAIRS $W/pairs.tsv || awk -v OFS='\t' 'NR > 1 {e[++n] = $1; c[n] = $2; h = $1; sub(/_(MATERNAL|PATERNAL)/, "", h); a[n] = h} END {for (i = 1; i <= n; i++) for (j = i + 1; j <= n; j++) if (c[i] != c[j] && a[i] != a[j]) print e[i], e[j], 1}' $DOM > $W/pairs.tsv; EX="--trans $(($(wc -l < $W/pairs.tsv) * $6)) $W/pairs.tsv"; }
  $E/python3 $T/sim_hic_null.py simulate $SD $SF $W/sim --pairs-per-kb $5 --read-len 150 --profile $PF --seed $4 --dist $DI $EX
  for r in 1 2; do zcat $W/sim_R$r.fastq.gz > $W/R$r.fq; done
fi
date; for r in 1 2; do singularity exec --bind $W:/w --bind $ID:/index $SIF /usr/local/anaconda/envs/HiC-Pro_v3.0.0/bin/bowtie2 --very-sensitive-local -L 30 --score-min G,20,8 --local --reorder --time -p $((SLURM_CPUS_PER_TASK / 2)) -x /index/$IN -U /w/R$r.fq -S /w/$r.sam 2> $W/bt2.$r.log & Q+=($!); done; for p in ${Q[@]}; do wait $p; done; tail -n 7 $W/bt2.?.log; date
$E/python3 $T/hic_contact_reads.py $W/1.sam $W/2.sam $DOM $W/o.tsv.gz $A; cp $W/o.tsv.gz $O.part; mv $O.part $O; date; echo done
