#!/bin/bash
#SBATCH -p workers,highmem,1tbmem -c 16 --mem 64G -t 4:00:00 --exclude octopus05,octopus06,octopus07
# Pedigree check requested by the pedigree session (phrs-b1): rebuild the impg index of fig5_similarity_s.sbatch run 2972723
# (sim_pat, N=18) with the same binary (/home/erikg/.cargo/bin/impg, "impg 0.4.1", May 2026) on a node /scratch copy of the
# PAF, then verify every index entry with impg_index_verify. The run indexed one PAF (--alignment-files PAF -> PAF.impg).
# Usage: sbatch -o OUT/verify_pedigree.%j.log verify_pedigree_simpat.sbatch OUT VERIFY_BIN
set -euxo pipefail
O=${1:?out dir}; V=${2:?verifier}
IMPG=/home/erikg/.cargo/bin/impg
PAF=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/p1/n18/pat/filtered_paf/PAN027pat_vs_PAN011_joint.18to18.paf.gz
ls -la $IMPG $PAF; md5sum $IMPG; $IMPG --version
W=$(mktemp -d /scratch/guarracino/tmp/phrs/vped.XXXX); echo "work $W on $(hostname)"
cp $PAF $W/; P=$W/$(basename $PAF); [ $(stat -c %s $P) -eq $(stat -c %s $PAF) ]; echo $P > $W/paf.list
echo "$(date) index"; $IMPG index --alignment-list $W/paf.list -i $W/idx.impg -t 16
head -c 8 $W/idx.impg; echo
echo "$(date) verify"; $V $W/idx.impg $W/paf.list $O/vped.simpat 16
echo "$(date) done"
