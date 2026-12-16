#!/bin/bash
#SBATCH -J fixqv -c 24 --mem=96G -t 12:00:00 --exclude=octopus05,octopus06,octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/fix_chr18_qv.%j.log
# QV after the PAN028#2 chr18 site fix (rule: Merqury QV before/after and a per-change Illumina k-mer check after every correction round).
# edit_kmers.py on the one new edit (SRC=r5_site, base coordinates, base = reasm_applied), then Merqury (merqury_run.sbatch, own Illumina
# k=21) of PAN028 with hap1 from round 4 (unchanged) and hap2 from round 5 -> merqury/v132r5/PAN028; compared with merqury/v132r4/PAN028.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; H="PAN028#2"; Q=v132_work/qv_in/round5; log(){ echo "[$(date -Is)] $*"; }
B=/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools; BG=/gnu/store/0p13ydr7lj09jvcc7z159nyhpv1mly6g-htslib-1.14/bin/bgzip
mkdir -p /scratch/$USER/tmp/phrs $Q v132_work/round5/kmers; log "start on $(hostname)"
$B view -i 'INFO/SRC="r5_site"' -Oz -o v132_work/round5/$H.site.vcf.gz v132_work/round5/$H.final.vcf.gz; log "site edits: $($B view -H v132_work/round5/$H.site.vcf.gz | wc -l)"
python3 scripts_tmp/edit_kmers.py $H v132_work/round5/$H.site.vcf.gz v132_work/reasm_applied/$H.fa v132_work/round5/kmers/$H; cat v132_work/round5/kmers/$H.tsv
ln -sfn $D/v132_work/qv_in/round4/PAN028#1.fa.gz $Q/PAN028#1.fa.gz; $BG -@ 8 -c v132_work/round5/$H.fa > $Q/$H.fa.gz
[ "$(zcat $Q/$H.fa.gz | md5sum)" = "$(md5sum < v132_work/round5/$H.fa)" ]; log "Merqury inputs in $Q"
SLURM_CPUS_PER_TASK=24 bash scripts_tmp/merqury_run.sbatch $D PAN028 $Q v132r5
log "QV v1.3.2 (round 4):"; cat merqury/v132r4/PAN028/PAN028.qv; log "QV after the site fix:"; cat merqury/v132r5/PAN028/PAN028.qv
log "DONE"
