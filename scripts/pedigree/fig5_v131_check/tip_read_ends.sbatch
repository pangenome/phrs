#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J tip_ends
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/tip_ends.%j.log
# PAN027 h1 chr22q (released v1.3.1): for every primary HiFi and ONT read that crosses the anchor 30 kb before the released end
# (48,444,211, unique sequence), how far the read goes past the anchor (tip_read_ends.py). Out: corrected_release/endfix_figdata/chr22q_tip_read_ends.tsv
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; O=$D/corrected_release/endfix_figdata/chr22q_tip_read_ends.tsv
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; P="python3 $D/scripts_tmp/tip_read_ends.py"; A=48444211
log () { echo "[$(date -Is)] $*" >&2; }
test ! -e $O
log "start on $(hostname), anchor PAN027#1#chr22:$A, out $O"
HEADER=1 $P $A header < /dev/null > $O
for b in hifi/bam/SRR*.PAN027.v131.bam; do log "HiFi $b"; $S view -F 0x904 $b "PAN027#1#chr22:$A-$A" | $P $A hifi; done >> $O
for b in ont_full/SRR*.PAN027.v131.cram; do log "ONT $b"; $S view -F 0x904 -T $D/cram_refs/norm_v131.PAN027.fa.gz $b "PAN027#1#chr22:$A-$A" | $P $A ont; done >> $O
log "reads: $(tail -n +2 $O | cut -f1 | sort | uniq -c | tr '\n' ' ')"; log "end"
