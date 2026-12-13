#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=48G
#SBATCH -t 6:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11,tux05
#SBATCH -J smrtcheck
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/smrtcheck.%j.log
# For each candidate PacBio run (scripts_tmp/smrt_candidates.tsv: run, person; reads in hifi/smrt_check/RUN.fq, 600 per run from SRA):
# minimap2 2.31 map-hifi to the person's released diploid (g1/mmi/v131/SM.hifi.mmi), then smrt_cell_match.py against every
# DeepConsensus run of that person we hold (hifi/bam/SRR*.SM.v131.bam). out: hifi/smrt_check/match.tsv
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=hifi/smrt_check/match.tsv; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; MM=$D/scripts_tmp/minimap2-2.31/minimap2
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/smrt.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
echo "[$(date -Is)] start on $(hostname), minimap2 $($MM --version)"
printf 'run\tperson\tdc_run\ttested\tmatched\tfraction\n' > $W/match.tsv
while IFS=$'\t' read -r r s; do
  $MM -t 16 -ax map-hifi --secondary=no g1/mmi/v131/$s.hifi.mmi hifi/smrt_check/$r.fq 2> $W/$r.mm.log > $W/$r.sam
  python3 scripts_tmp/smrt_cell_match.py $S $W/$r.sam $r $s $(ls hifi/bam/SRR*.$s.v131.bam) >> $W/match.tsv
  echo "[$(date -Is)] $r $s done"; done < scripts_tmp/smrt_candidates.tsv
cp $W/match.tsv $O; awk -F'\t' 'NR == 1 || $6 >= 0.05' $O; echo "[$(date -Is)] DONE"
