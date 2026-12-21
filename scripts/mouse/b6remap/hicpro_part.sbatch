#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 48
#SBATCH --mem=180G
#SBATCH -t 48:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,tux05
# tux05 excluded: singularity cannot create loop devices there
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap/logs/%x.%j.log
# HiC-Pro 3.0.0 mapping + proc_hic on one part of one Zuo 2021 run against the haploid B6 + mhaESC X/Y/M reference (index_b6xym), with the
# paper's config (hicpro/config-hicpro.txt) except N_CPU, REFERENCE_GENOME, index and chrom.sizes. Part P of K takes read pairs
# floor(N*(P-1)/K)+1 .. floor(N*P/K) (N from the SRA record); the job checks it got exactly that many records from each mate. HiC-Pro
# treats parts of one sample as its own chunks; merge_persample (hicpro_merge.sbatch) sort-merges and removes duplicates over all parts.
# Keeps on moosefs: the part's validPairs (and other pair classes), mapping and pairing stats, logs. BAMs and FASTQ stay on node scratch.
# usage: sbatch -J hp_SAMPLE_pP hicpro_part.sbatch SAMPLE SRR P K N FQ1 FQ2
set -euxo pipefail
S=$1; SRR=$2; P=$3; K=$4; N=$5; FQ1=$6; FQ2=$7
date; hostname; echo "sample $S run $SRR part $P of $K, pairs in run $N, cpus $SLURM_CPUS_PER_TASK"
IMG=/moosefs/guarracino/sifs/hicpro-latest.simg; PIGZ=/gnu/store/0fg447ng3a9rp1xiazisipcgaxmcx3pl-pigz-2.7/bin/pigz
R=/moosefs/guarracino/HPRCv2/PHR_III/mouse_T2T/b6remap; IDX=$R/index_b6xym; O=$R/hicpro/parts/$S/p$P
[ ! -e $O ] || { echo "ERROR $O exists, never overwrite"; exit 1; }
W=/scratch/guarracino/tmp/phrs/hp.$S.p$P.$SLURM_JOB_ID; mkdir -p $W/in/$S $W/index $W/output; trap 'rm -rf $W' EXIT
a=$(( N * (P - 1) / K )); b=$(( N * P / K )); n=$(( b - a )); echo "pairs $((a+1))..$b ($n)"
# awk stops after the last wanted line, so zcat ends on SIGPIPE: pipefail is off for this pipe only, and the line count below is the check
cut1() { set +o pipefail; zcat $1 | awk -v a=$((4*a)) -v b=$((4*b)) -v f=$3 'NR > b {exit} NR > a {print; c++} END {print c + 0 > f}' | $PIGZ -1 -p 8 > $2; }
cut1 $FQ1 $W/in/$S/${S}_p${P}_R1.fastq.gz $W/r1.lines & cut1 $FQ2 $W/in/$S/${S}_p${P}_R2.fastq.gz $W/r2.lines & wait
l1=$(cat $W/r1.lines); l2=$(cat $W/r2.lines); echo "$(date) lines R1 $l1 R2 $l2, expected $((4*n))"
[ "$l1" -eq $((4*n)) ] && [ "$l2" -eq $((4*n)) ] || { echo "ERROR record count"; exit 1; }
# the FASTQ records are not in the order of the SRA read numbers (written in blocks), so parts are cut by position; fastq_pair_check.sbatch
# proves for the whole run that both mates have the same order and that every read number occurs once. Here only the first pair is compared.
n1=$(set +o pipefail; $PIGZ -dc $W/in/$S/${S}_p${P}_R1.fastq.gz 2>/dev/null | head -1 | cut -d' ' -f1); n2=$(set +o pipefail; $PIGZ -dc $W/in/$S/${S}_p${P}_R2.fastq.gz 2>/dev/null | head -1 | cut -d' ' -f1)
echo "first read R1 $n1 R2 $n2"; [ -n "$n1" ] && [ "$n1" = "$n2" ] || { echo "ERROR mates differ"; exit 1; }
cp $IDX/mouse_b6xym.*bt2 $W/index/; cp $IDX/chrom.sizes $W/
sed -E "s|^N_CPU = .*|N_CPU = $SLURM_CPUS_PER_TASK|; s|^REFERENCE_GENOME = .*|REFERENCE_GENOME = mouse_b6xym|; s|^BOWTIE2_IDX_PATH = .*|BOWTIE2_IDX_PATH = /input/index|" \
  /moosefs/guarracino/HPRCv2/data/mouse_T2T/hic/hicpro/config-hicpro.txt > $W/config-hicpro.txt
python3 -c "import sys; a=open(sys.argv[1]).read().splitlines(); b=open(sys.argv[2]).read().splitlines(); d=[(x,y) for x,y in zip(a,b) if x!=y]; print(*d, sep='\\n'); assert len(a)==len(b) and len(d)==3, d" /moosefs/guarracino/HPRCv2/data/mouse_T2T/hic/hicpro/config-hicpro.txt $W/config-hicpro.txt
echo "$(date) HiC-Pro start"
singularity exec --bind $W:/input:ro --bind $W/output:/output $IMG /bin/bash -c "export PATH=/usr/local/anaconda/envs/HiC-Pro_v3.0.0/bin:/HiC-Pro_3.0.0/bin:/HiC-Pro_3.0.0/scripts:\$PATH; HiC-Pro -i /input/in -o /output/hicpro_output -c /input/config-hicpro.txt -s mapping -s proc_hic"
echo "$(date) HiC-Pro done"; H=$W/output/hicpro_output
ls -la $H/hic_results/data/$S/ $H/bowtie_results/bwt2/$S/; cat $H/bowtie_results/bwt2/$S/*stat
mkdir -p $O.part/data $O.part/stats; cp $H/hic_results/data/$S/*Pairs $O.part/data/; cp $H/bowtie_results/bwt2/$S/*stat $O.part/stats/
cp -r $H/logs $O.part/; mv $O.part $O; ls -la $O/data; echo "validPairs lines $(wc -l < $O/data/*.validPairs)"
date; echo done
