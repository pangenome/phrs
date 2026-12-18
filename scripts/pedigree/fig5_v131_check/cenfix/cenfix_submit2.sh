#!/bin/bash
# Second cenfix round: the released v1.3.1 paternal scan (n18_rel131, own mask from annot_v131b) and the two permuted parent-child
# pairs (v132/perm, own masks of the PAN027 paternal and maternal v1.3.2 queries, the same query FASTA as the true scans), each with
# the CHM13 mask (reproduction) and the own mask, then the drawn runs. New dirs under v132/cenfix: rel131_{repro,own}, perm_{repro,own}.
# usage: bash cenfix_submit2.sh MASK131_DIR   (cen_mask.py output with rel131pat.own_cen.bed)
set -euxo pipefail
M=$1; HERE=$(cd "$(dirname "$0")" && pwd)
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; V=$D/v132; C=$V/cenfix
EXC=--exclude=octopus05,octopus06,octopus07,octopus11; CHM=/moosefs/erikg/phrs/data/chm13-annotations.bed
log () { echo "[$(date '+%F %T %Z')] $*" >&2; }
for r in rel131_repro rel131_own perm_repro perm_own; do ssh octopus01 test ! -e $C/$r || { echo "ERROR $C/$r exists" >&2; exit 1; }; done
ssh octopus01 test ! -e $C/masks/rel131pat.own_cen.bed || { echo "ERROR mask exists" >&2; exit 1; }
scp -q $M/rel131pat.own_cen.bed octopus01:$C/masks/rel131pat.own_cen.bed; scp -q $M/cen_mask.log octopus01:$C/masks/cen_mask.rel131.log
scp -q $M/cen_windows.tsv octopus01:$C/masks/cen_windows.rel131.tsv; scp -q $HERE/cenfix_runs.sbatch octopus01:$C/scripts/
ssh octopus01 "md5sum $C/masks/rel131pat.own_cen.bed $C/scripts/cenfix_runs.sbatch $C/scripts/cenfix_sim.sbatch"; md5sum $M/rel131pat.own_cen.bed $HERE/cenfix_runs.sbatch $HERE/cenfix_sim.sbatch
declare -A J
sim () {  # NAME CID INPUTS OLD BED OUT
  J[$1]=$(ssh octopus01 sbatch --parsable -D $C -p tux,highmem $EXC -J cenfix_$1 -o $C/logs/sim_$1.%j.log $C/scripts/cenfix_sim.sbatch $2 $3 $4 $5 $6); log "sim $1 job ${J[$1]}"; }
P=PAN027pat_vs_PAN011_joint
sim rel131_repro $P $D/inputs_v131 $V/n18_rel131/pat $CHM $C/rel131_repro/n18_rel131/pat
sim rel131_own $P $D/inputs_v131 $V/n18_rel131/pat $C/masks/rel131pat.own_cen.bed $C/rel131_own/n18_rel131/pat
for x in PAN027pat_vs_PAN010_joint:pat PAN027mat_vs_PAN011_joint:mat; do CID=${x%:*}; T=${x#*:}
  sim perm_repro_$T $CID $V/inputs_perm $V/perm/$CID $CHM $C/perm_repro/$CID
  sim perm_own_$T $CID $V/inputs_perm $V/perm/$CID $C/masks/$T.own_cen.bed $C/perm_own/$CID; done
for r in repro own; do
  J[runs_$r]=$(ssh octopus01 sbatch --parsable -D $C -d afterok:${J[rel131_$r]}:${J[perm_${r}_pat]}:${J[perm_${r}_mat]} -J cenfix_runs_$r -o $C/logs/runs2_$r.%j.log \
    $C/scripts/cenfix_runs.sbatch $V/scripts $P:$D/inputs_v131:$C/rel131_$r/n18_rel131/pat:$C/rel131_$r/runs_rel131/pat \
    PAN027pat_vs_PAN010_joint:$V/inputs_perm:$C/perm_$r/PAN027pat_vs_PAN010_joint:$C/perm_$r/PAN027pat_vs_PAN010_joint/runs \
    PAN027mat_vs_PAN011_joint:$V/inputs_perm:$C/perm_$r/PAN027mat_vs_PAN011_joint:$C/perm_$r/PAN027mat_vs_PAN011_joint/runs); log "runs $r job ${J[runs_$r]}"; done
for k in "${!J[@]}"; do printf "%s\t%s\t%s\n" "$(date -Is)" "$k" "${J[$k]}"; done | sort -k2 | tee -a $HERE/submitted.tsv
