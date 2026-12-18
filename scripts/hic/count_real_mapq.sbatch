#!/bin/bash
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus07
# Fraction of real HG002 Hi-C valid pairs with MAPQ >= 1 and >= 2 on both reads (HiC-Pro allValidPairs columns 11 and 12),
# the real-read values quoted in Methods (read simulation). usage: sbatch count_real_mapq.sbatch ALLVALIDPAIRS
set -euxo pipefail
AVP=$1; log () { echo "[$(date -Is)] $*"; }
[ -s "$AVP" ] || { echo "ERROR $AVP missing or empty"; exit 1; }
log "host $(hostname); input $AVP ($(stat -c %s $AVP) bytes)"
awk -F'\t' '{t++; if ($11>=1 && $12>=1) a++; if ($11>=2 && $12>=2) b++} END {printf "total %d; MAPQ >= 1 on both reads %d (%.4f); MAPQ >= 2 on both reads %d (%.4f)\n", t, a, a/t, b, b/t}' $AVP
log done
