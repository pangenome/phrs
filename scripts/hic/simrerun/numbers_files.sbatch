#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 1
#SBATCH -t 01:00:00
#SBATCH --exclude=octopus02,octopus05,octopus06,octopus07
# The run's copies of the files that scripts/hic/similarity_contact_numbers.py reads from the repository folders
# paper_prep/_brainstorming/{sim_hic_null,similarity_contact_sources}, under their repository names, in X/numbers_files
# (numbers_map.tsv: repository name -> path in X; built from the md5 matches of simchain/local_to_cluster.tsv). Two files had no
# match in simhic and are made as the inventory found them: sim_hic_null/rerun_porec.compare.txt = the 'differing pixels' line
# of the Pore-C rerun follow-up log (NUM_FU_PORECV2_LOG, this run's job), sim_hic_null/rerun_porec.log.filtered = the
# '[20..] ... (sorted pairs|pairs after dedup)' lines of logs/rerun_porec2.2890449.log (PHR-independent rerun, symlinked).
# The errrate_, errrate3 and errrate4 tables of the 2026-11 sc_sources come from superseded jobs that the rerun does not
# repeat; they are reported as absent. Any other absent file stops the job.
# usage: sbatch numbers_files.sbatch X   (env NUM_FU_PORECV2_LOG)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
X=$1; O=$X/numbers_files; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }
L=${NUM_FU_PORECV2_LOG:?log of the rerun_followup.sh porec job}
log () { echo "[$(date -Is)] $*"; }
k=0; a=0; bad=0
while IFS=$'\t' read -r rel src; do
  [ "$rel" = repo_path_under_paper_prep_brainstorming ] && continue
  mkdir -p $O/$(dirname $rel)
  case $src in
    SPECIAL:compare) grep -h 'differing pixels' $L | grep -v '^+' > $O/$rel; k=$((k + 1));;
    SPECIAL:porec_log) grep -a -E '^\[20.*(sorted pairs|pairs after dedup)' $X/logs/rerun_porec2.2890449.log > $O/$rel; k=$((k + 1));;
    *) if [ -e $X/$src ]; then cp $X/$src $O/$rel; k=$((k + 1))
       elif [[ $rel =~ /errrate/errrate(_|3_|4_) ]]; then log "absent (superseded job, not rerun): $rel <- $src"; a=$((a + 1))
       else log "ERROR missing $X/$src for $rel"; bad=$((bad + 1)); fi;;
  esac
done < $X/numbers_map.tsv
log "copied $k files into $O; absent superseded $a; missing $bad"
[ $bad -eq 0 ] || { echo "ERROR $bad files missing"; exit 1; }
log "done"
