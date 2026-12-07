#!/bin/bash
# Rebuild release_v1.3.1-patch1 after the audit fixes (2026-12-04): package, VCF + chain, collaborator VCF, zoom data, end-fix reads,
# audit, manifest md5, each as an sbatch job with dependencies. Needs no release_v1.3.1-patch1 (the user removes the old one).
# usage (octopus01, in washu_v131): bash scripts_tmp/patch1_rebuild_chain.sh AFTER_JOB_IDS|none   (colon list the package waits for)
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; T=scripts_tmp; A=$1
X=--exclude=octopus05,octopus06,octopus07,octopus11,tux05   # tux05: wfa2_global exits 127 there (2026-12-04)
[ -e release_v1.3.1-patch1 ] && { echo "ERROR release_v1.3.1-patch1 exists"; exit 1; }
if [ "$A" = none ]; then p=$(sbatch --parsable $X $T/make_patch1_package.sbatch); else p=$(sbatch --parsable $X -d afterok:$A $T/make_patch1_package.sbatch); fi
v=""; for s in PAN010 PAN011 PAN027 PAN028; do v="$v:$(sbatch --parsable $X -J p1vcf_$s -d afterok:$p $T/patch1_vcf.sbatch $s)"; done
c=$(sbatch --parsable $X -d afterok${v} $T/collab_vcf.sbatch)
z=$(sbatch --parsable $X -d afterok${v} $T/zoom_figdata.sbatch)
e=$(sbatch --parsable $X -d afterok:$p $T/endfix_reads_patch1.sbatch)
a=$(sbatch --parsable $X -d afterok:$c $T/patch1_audit.sbatch)
m=$(sbatch --parsable $X -d afterok:$p $T/manifest_check.sbatch)
echo "package $p vcf ${v#:} collab $c zoom $z endfix $e audit $a md5 $m"
