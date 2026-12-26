#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=45G
#SBATCH -t 6:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# Known answer for contact_read_check.py: CiFi (or, with ASSAY=porec, Pore-C) reads simulated without contacts between ends (distances, lengths and errors of the real monomers), through contact_reads.sbatch as the real ones.
# With N_PAIR (more than 0) also N_PAIR reads with one monomer in each of the two PHRs for every pair of ends of different arms (true contacts, to measure how many the check can recognize).
# DOMAINS, EXT, PAIRS and READ_DOMAINS (environment) give other places than the PHRs: windows and sequence for the simulation, pairs of windows for the true contacts, and the windows of contact_reads.py.
# usage: [ASSAY=porec] SCRIPTS=DIR sbatch contact_reads_sim.sbatch SEED READS_PER_KB OUT_PREFIX [N_PAIR]   (writes OUT_PREFIX.fastq.gz, .truth.tsv and .tsv.gz)
set -euxo pipefail
SD=$1; RK=$2; O=$3; TR=${4:-0}; T=${SCRIPTS:?}; X=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33; R=$X/realdist; E=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin; DOM=${DOMAINS:-$X/hg002_null.domains.tsv}; SF=${EXT:-$X/hg002_null.ext.fa.gz}; m=monomers.tsv.gz; date; hostname
[ ! -e $O.tsv.gz ]; mkdir -p $(dirname $O) /scratch/$USER/tmp/phrs; V=$(mktemp -d /scratch/$USER/tmp/phrs/crs.XXXX); trap 'rm -rf $V' EXIT
[ -n "${PAIRS:-}" ] && cp $PAIRS $V/pairs.tsv || awk -v OFS='\t' 'NR > 1 {e[++n] = $1; c[n] = $2; h = $1; sub(/_(MATERNAL|PATERNAL)/, "", h); a[n] = h} END {for (i = 1; i <= n; i++) for (j = i + 1; j <= n; j++) if (c[i] != c[j] && a[i] != a[j]) print e[i], e[j], 1}' $DOM > $V/pairs.tsv; EX=; [ $TR = 0 ] || EX="--trans $(($(wc -l < $V/pairs.tsv) * TR)) $V/pairs.tsv"
case ${ASSAY:=cifi} in
  cifi) o="GATC $V/sim --sub 0.0005 --ins 0.00025 --dele 0.00025 --profile $R/profiles/hg002_cifi_every10.tsv.gz --dist $T/dist_cifi.adj2.tsv --lengths $R/profiles/w_cifi_every15.$m --lengths-sim $R/cifi_len_61/$m,$R/cifi_len_71/$m,$R/cifi_len_81/$m";;
  porec) o="CATG $V/sim --sub 0.005 --ins 0.0025 --dele 0.0025 --profile $X/profiles/hg002_porec_whole.tsv.gz --dist $T/dist_porec.adj2.tsv --lengths $R/profiles/w_porec1_every150.$m,$R/profiles/w_porec2_every150.$m --lengths-sim $R/porec_len_61/$m";;
  *) echo "ERROR assay $ASSAY"; exit 2;;
esac
$E/python3 $T/sim_porec_null.py simulate $DOM $SF $o --reads-per-kb $RK --seed $SD $EX
cp $V/sim.fastq.gz $O.fastq.gz; cp $V/sim.truth.tsv $O.truth.tsv; date; bash $T/contact_reads.sbatch $ASSAY $V/sim.fastq.gz 1 0 $O.tsv.gz ${READ_DOMAINS:-$DOM}; date
