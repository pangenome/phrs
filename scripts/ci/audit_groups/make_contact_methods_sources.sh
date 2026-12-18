#!/bin/bash
# Copies the compact final-set sources of the audit group contact_methods from octopus01 (read only: cat, md5sum, grep, head, ls, one python read of mcool attributes)
# into /home/guarracino/git/phrs/data/audit_sources/contact_methods/ and writes MANIFEST.tsv (file, origin, origin_md5, how).
# Final set: the simulation chain FIN (bash run_simchain.sh fin, directory simhic_final33, final calls w500final33.f773342) and the paper's Hi-C, Pore-C and CiFi runs of March 2026 (PHR independent).
# usage: bash make_contact_methods_sources.sh   (rerun: overwrites the copies)
set -euxo pipefail
H=octopus01; B=/moosefs/guarracino/HPRCv2/PHR_III; S33=$B/simhic_final33; HC=$B/HiC
O=/home/guarracino/git/phrs/data/audit_sources/contact_methods; mkdir -p $O; M=$O/MANIFEST.tsv
printf 'file\torigin\torigin_md5\thow\n' > $M
log () { echo "[$(date '+%F %T %Z')] $*"; }
fetch () {  # fetch REMOTE_DIR LOCAL_SUBDIR FILE...   (xz -9e when the copy exceeds 100 kB)
  local d=$1 l=$2; shift 2; mkdir -p $O/$l
  ssh $H "cd $d && md5sum $*" > $O/$l/.md5.tmp
  ssh $H "cd $d && tar chf - $*" | tar xf - -C $O/$l
  for f in "$@"; do
    local m=$(grep -F " $f" $O/$l/.md5.tmp | cut -c1-32); [ "$(md5sum < $O/$l/$f | cut -c1-32)" = "$m" ] || { echo "ERROR md5 differs for $f"; exit 1; }
    local how=copied; if [ $(stat -c %s $O/$l/$f) -gt 100000 ]; then xz -9e -f $O/$l/$f; how="copied, then xz -9e"; f=$f.xz; fi
    printf '%s\t%s\t%s\t%s\n' "$l/$f" "$H:$d/${f%.xz}" "$m" "$how" >> $M; log "copied $d/$f -> $l ($(stat -c %s $O/$l/$f) bytes)"
  done
  rm $O/$l/.md5.tmp
}
derive () {  # derive LOCAL_FILE ORIGIN HOW REMOTE_COMMAND   (output of the read-only command, md5 of the output as origin_md5)
  local f=$1 o=$2 how=$3; shift 3; mkdir -p $(dirname $O/$f); ssh $H "$*" > $O/$f; printf '%s\t%s\t%s\t%s\n' "$f" "$o" "$(md5sum < $O/$f | cut -c1-32)" "$how" >> $M; log "derived $f ($(wc -c < $O/$f) bytes): $how"
}
log "start"
# 1. end sets and domains of the final run
fetch $S33 final33 hg002_phr.bed chm13_phr.bed hg002_null.domains.tsv chm13_null.domains.tsv
# 2. numbers_files of the final run (job 2955265), the inputs of scripts/hic/similarity_contact_numbers.py
N=$S33/numbers_files
fetch $N/similarity_contact_sources numbers_files/similarity_contact_sources rerun_cifi.compare.txt rerun_cifi.log.filtered mapq_filter_counts.txt sim_log_lines.tsv read_lengths.tsv errrate/errrate6_hg002_m1.rates.tsv errrate/errrate6_hg002_m2.rates.tsv errrate/errrate6_chm13_m1.rates.tsv errrate/errrate6_chm13_m2.rates.tsv errrate/errrate6_porec.rates.tsv
fetch $N/sim_hic_null numbers_files/sim_hic_null rerun_porec.compare.txt hg002_null_pk40.rates_by_mapq.tsv hg002_null_pk40.misassign.tsv realistic/null_wprof_pk40.rates_by_mapq.tsv realistic/chm13_null_wprof_pk40.rates_by_mapq.tsv realistic/hg002_hic_whole.real_rates.tsv realistic/chm13_hic_whole.real_rates.tsv \
  calib/hg002_hic_wprof.summary.tsv calib/hg002_hic.summary.tsv calib/chm13_hic_wprof.summary.tsv calib/hg002_porec_mq1_wprof.summary.tsv calib/hg002_cifi_mq1.summary.tsv \
  corrected_res/hg002_hic_wprof.50000.global_test.tsv corrected_res/hg002_hic_wprof.20000.global_test.tsv corrected_res/chm13_hic_wprof.50000.global_test.tsv corrected_res/chm13_hic_wprof.20000.global_test.tsv \
  corrected_res/hg002_porec_wprof.50000.global_test.tsv corrected_res/hg002_porec_wprof.20000.global_test.tsv corrected_res/hg002_cifi.50000.global_test.tsv corrected_res/hg002_cifi.20000.global_test.tsv \
  corrected_res/hg002_hic_wprof.50000.subtract.log \
  rebalance/hg002_mapq2_default.weights.log rebalance/hg002_mapq2_madmax0.weights.log rebalance/chm13_mapq2_default.weights.log rebalance/chm13_mapq2_madmax0.weights.log \
  rebalance/hg002_mapq2_default.50000.global_test.tsv rebalance/hg002_mapq2_madmax0.50000.global_test.tsv rebalance/chm13_mapq2_default.50000.global_test.tsv rebalance/chm13_mapq2_madmax0.50000.global_test.tsv
fetch $S33/analysis/community_based/50000bp final33/contact_matrices chm13_contact_matrix.tsv hg002_contact_matrix.tsv hg002_porec_contact_matrix.tsv hg002_cifi_contact_matrix.tsv  # arm-level matrices (symbolic links to upstream/*_50000) the controlled tests read
# 3. unique bins (jobs 2955263 and 2955264, threshold 0.05)
fetch $S33/uniqbins5 uniqbins5 mantel.t0.05.unique.tsv mantel.t0.05.allsame.tsv mantel.t0.05.all.tsv hg002.t0.05.HG002_HiC.regions.tsv hg002.t0.05.HG002_PoreC.regions.tsv hg002.t0.05.HG002_CiFi.regions.tsv chm13.t0.05.CHM13_HiC.regions.tsv
derive uniqbins5/uniqbins.2955263.args.txt "$H:$S33/logs/uniqbins.2955263.log" "grep -a ' args {' (the lines that print the arguments of unique_bins_contacts.py)" "grep -a ' args {' $S33/logs/uniqbins.2955263.log"
# 4. Hi-C processing of the paper (March 2026): HiC-Pro configuration and logs
for g in HG002 CHM13; do fetch $HC/$g hicpro/$g config-hicpro.txt hicpro_output/logs/001/mapping_step1.log hicpro_output/logs/001/build_raw_maps.log; done
derive hicpro/hicpro_image_conda_meta.txt "$H:/moosefs/guarracino/sifs/hicpro-latest.simg (conda-meta of /usr/local/anaconda/envs/HiC-Pro_v3.0.0)" "singularity exec ... grep of name and version in conda-meta/{bowtie2,samtools,python}-*.json" \
  "singularity exec /moosefs/guarracino/sifs/hicpro-latest.simg /bin/bash -c 'cd /usr/local/anaconda/envs/HiC-Pro_v3.0.0/conda-meta; for f in bowtie2-*.json samtools-*.json python-3*.json; do echo \$f; grep -E \"^  \\\"(name|version)\\\"\" \$f; done' 2>/dev/null"
derive hicpro/hicpro_image_bowtie2_version.txt "$H:/moosefs/guarracino/sifs/hicpro-latest.simg (/usr/local/anaconda/envs/HiC-Pro_v3.0.0/bin/bowtie2-align-s, the binary that HiC-Pro called)" "singularity exec ... bowtie2-align-s --version | head -1" \
  "singularity exec /moosefs/guarracino/sifs/hicpro-latest.simg /bin/bash -c '/usr/local/anaconda/envs/HiC-Pro_v3.0.0/bin/bowtie2-align-s --version 2>&1 | head -1' 2>/dev/null"
derive hicpro/porec_1.0-rebuilt.conda_meta.txt "$H:/moosefs/guarracino/condatools/porec/1.0-rebuilt/conda-meta" "ls | grep of the packages named in the paper" \
  "ls /moosefs/guarracino/condatools/porec/1.0-rebuilt/conda-meta | grep -E '^(bowtie2|cooler|minimap2|numpy|pairtools|pandas|pore-c-py|python|samtools|scipy)-[0-9]'"
derive hicpro/mcool_balance_attrs.tsv "$H:$HC/{HG002/hicpro_output/cool/HG002.mcool,CHM13/hicpro_output/cool/CHM13.mcool,HG002/porec_output/porec.mcool,HG002/cifi_output/cifi.mcool}" "h5py read of the attributes of resolutions/R/bins/weight (cooler balance) and of the resolution names" \
  "/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 -c \"
import h5py
H='$HC'
print('matrix\tresolution_bp\tignore_diags\tcis_only\tmad_max\tmin_nnz\tconverged')
for n, p in (('HG002_hic', H+'/HG002/hicpro_output/cool/HG002.mcool'), ('CHM13_hic', H+'/CHM13/hicpro_output/cool/CHM13.mcool'), ('HG002_porec', H+'/HG002/porec_output/porec.mcool'), ('HG002_cifi', H+'/HG002/cifi_output/cifi.mcool')):
    f = h5py.File(p, 'r')
    for r in sorted(f['resolutions'].keys(), key=int):
        a = f['resolutions'][r]['bins']['weight'].attrs
        print('\t'.join([n, r] + [str(a[k]) for k in ('ignore_diags', 'cis_only', 'mad_max', 'min_nnz', 'converged')]))
\""
derive hicpro/cooler_balance_help.txt "$H:/moosefs/guarracino/condatools/porec/1.0-rebuilt/lib/python3.12/site-packages/cooler/cli/balance.py" "sed -n 31,38p (help text and default of --ignore-diags)" \
  "sed -n 31,38p /moosefs/guarracino/condatools/porec/1.0-rebuilt/lib/python3.12/site-packages/cooler/cli/balance.py"
# 5. software line of the final contact_stats runs
derive logs/upstream_HG002_50000.2955197.versions.txt "$H:$S33/logs/upstream_HG002_50000.2955197.log" "grep -m1 of the line that prints python, cooler, numpy, scipy, pandas and sklearn versions" "grep -a -m1 '^\[20.*3\.12' $S33/logs/upstream_HG002_50000.2955197.log | cut -c1-120"
for k in "wprof_hg002.2889801" "wprof_chm13.2889806" "wprof_porec.2889812"; do derive logs/$k.every.txt "$H:$S33/logs/$k.log" "grep -a -m1 of the line 'assay ...; every Nth read of each of:' with the file list cut" "grep -a -m1 '^\[20.*assay' $S33/logs/$k.log | sed 's/ of each of:.*/ of each of: ...file list.../'"; done
log "done"; wc -l $M
