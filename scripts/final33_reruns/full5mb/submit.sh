#!/bin/bash
# Exact 5 Mb PHR call on all 18,794 final-set flanks (referee 1 major point 8), split over the octopus and tux nodes.
# The full all-vs-one PAF set is the union of paf_F001_fixed (1,110 saturated targets x all queries), paf_rev_F001_fixed
# (17,684 other targets x the 1,110 saturated queries) and paf_oth_F001 (other targets x other queries, array 2973097 + lambda01).
# Same scheme as reduced_call.sbatch (exact at 500 kb, 20/20 calls and 709/709 windows): the targets go round robin into K chunks.
# The call of chunk k indexes the PAFs of its own targets plus every record of the other PAFs whose query is in chunk k.
# Step 1 shard.sbatch (array): one pass over all PAFs writes each record whose query chunk differs from its target chunk to
# revshard/k<query chunk>/t<task>.paf.gz and counts them. Step 2 chunk.sbatch (array 0..K-1, after step 1): checks the shard
# counts, then runs flank5mb_phr_call.sbatch (paper caller and parameters, impg f773342) on chunk k.
# usage: bash submit.sh K SHARD_TASKS OUTNAME CHUNK_CPUS [SBATCH_DEPENDENCY]
set -euxo pipefail
K=$1; NT=$2; S=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/sat5mb; O=$S/$3; C=$4; D=${5:+-d $5}; H=$(cd $(dirname $0) && pwd)
[ ! -e $O ] || { echo "ERROR $O exists"; exit 1; }
mkdir -p $O/logs $O/counts $O/calls $O/bin; for k in $(seq 0 $((K - 1))); do mkdir $O/revshard/k$k -p; done
cp $H/shard.sbatch $H/chunk.sbatch $O/bin/
awk -v K=$K '{print $1 "\t" (NR - 1) % K}' $S/sat5mb.queries.txt > $O/chunks.tsv
for d in paf_F001_fixed paf_rev_F001_fixed paf_oth_F001; do find $S/$d/ -maxdepth 1 -name "*.paf.gz"; done | sort > $O/pafs.txt
echo "targets $(wc -l < $O/chunks.tsv), chunks $K, PAFs $(wc -l < $O/pafs.txt), shard tasks $NT"
[ $(wc -l < $O/pafs.txt) -eq 36478 ] || { echo "ERROR expected 36478 PAFs"; exit 1; }
A="-p allnodes --exclude octopus07"
J1=$(sbatch --parsable $A $D -J f5shard -a 1-$NT%32 -o $O/logs/shard.%A_%a.log $O/bin/shard.sbatch $O $NT $K)
J2=$(sbatch --parsable $A -c $C --mem $((C * 7))G -J f5chunk -a 0-$((K - 1)) -d afterok:$J1 -o $O/logs/chunk.%A_%a.log $O/bin/chunk.sbatch $O $NT $K)
echo "shard $J1, chunk $J2"
