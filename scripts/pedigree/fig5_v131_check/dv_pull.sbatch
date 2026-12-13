#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 4:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11,tux05
#SBATCH -J dvpull
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/dvpull.%j.log
# DeepVariant 1.10.0 (CPU build; octopus has no GPU) as a singularity image, the version of the GrandCanyon pipeline (r01-somatic,
# grandcanyon_somatic.sh:260 pins deepvariant:1.10.0-gpu by digest). Pull on node /scratch, test run_deepvariant --version, copy.
# out: washu_v131/containers/deepvariant_1.10.0.sif
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; O=$D/containers/deepvariant_1.10.0.sif; mkdir -p $D/containers
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/dvpull.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
export SINGULARITY_CACHEDIR=$W/cache SINGULARITY_TMPDIR=$W/tmp; mkdir -p $SINGULARITY_CACHEDIR $SINGULARITY_TMPDIR
echo "[$(date -Is)] start on $(hostname), $(singularity --version)"
cd $W; singularity pull --name dv.sif docker://google/deepvariant:1.10.0
singularity exec dv.sif /opt/deepvariant/bin/run_deepvariant --version
singularity exec dv.sif bash -c 'ls /opt/models; python3 -c "import tensorflow as tf; print(\"tensorflow\", tf.__version__)"'
sha256sum dv.sif; cp dv.sif $O.tmp; mv $O.tmp $O; ls -la $O; echo "[$(date -Is)] DONE"
