#!/bin/bash
#SBATCH -p allnodes
#SBATCH -c 16
#SBATCH --mem=128G
#SBATCH -t 2-00:00:00
# The paper's contact statistics and per-pair tables on the pggb graph rebuilt without the 28 ends:
# (1) the new arm distance matrix (graph_communities.sbatch, detect_communities.R) reordered to the paper's arm order,
#     values copied as text; (2) a regression test: sequence_hic_correlation.py with the paper's inputs must reproduce
#     the committed data/human_HG002_porec_20000bp_seqlevel.tsv; (3) contact_stats.sbatch (analyze_hic_communities.py:
#     Mantel, within/between) with the new similarity, PHR calls and arm distances, arm communities unchanged (identical
#     partition), for HG002 Hi-C, Pore-C, CiFi and CHM13 Hi-C at 50 and 20 kb; (4) sequence_hic_correlation.py per-pair
#     tables (Fig. 4a, ED1) with the new similarity and PHR FASTA index, same samples and resolutions.
# usage: sbatch graph_contact_stats.sbatch NEW_SIM_TSV_GZ NEW_PHR_FAI NEW_ARM_DIST NEW_CALLS SCRIPTS_DIR PAPER_SEQLEVEL_TSV OUT_DIR (new)
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
SIM=$1; FAI=$2; AD=$3; CALLS=$4; SD=$5; REF=$6; O=$7; [ -e $O ] && { echo "ERROR $O exists"; exit 1; }; mkdir -p $O/stats $O/seqlevel
log () { echo "[$(date -Is)] $*"; }
B=/moosefs/guarracino/HPRCv2; HC=$B/PHR_III/HiC; PY=/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3
SEQ=$B/scripts/community/sequence_hic_correlation.py; OLD_AD=$B/PHR_III/similarity/hprcv2.1Mb.subtelo.arm_dist_matrix.tsv
OLD_SIM=$B/PHR_III/pggb/hprcv2.1Mb.telo_trimmed.p95.id95/hprcv2.1Mb.telo_trimmed.p95.id95.fa.gz.6e0e250.11fba48.645f51d.smooth.final.similarity.tsv.gz
OLD_FAI=$B/PHR_III/hprcv2.1Mb.telo_trimmed.p95.id95.fa.gz.fai
log "host $(hostname); sim $SIM; fai $FAI ($(wc -l < $FAI) sequences); arm dist $AD; calls $CALLS ($(wc -l < $CALLS) lines); seq script md5 $(md5sum < $SEQ | cut -c1-32)"
$PY - $OLD_AD $AD $O/arm_dist_matrix.tsv <<'PY'
import sys
def rows(p): r = [l.rstrip("\n").split("\t") for l in open(p)]; return r[0][1:], {x[0]: dict(zip(r[0][1:], x[1:])) for x in r[1:]}
lo, _ = rows(sys.argv[1]); ln, M = rows(sys.argv[2])
if sorted(lo) != sorted(ln): raise SystemExit(f"FATAL: arm sets differ {sorted(set(lo) ^ set(ln))}")
with open(sys.argv[3], "w") as o:
    o.write("\t" + "\t".join(lo) + "\n")
    for a in lo: o.write(a + "\t" + "\t".join(M[a][b] for b in lo) + "\n")
print(f"arm distance matrix: {len(lo)} arms reordered to the paper's order", file=sys.stderr)
PY
log "regression test: paper inputs, HG002 Pore-C 20 kb"
$PY $SEQ --similarity $OLD_SIM --fai $OLD_FAI --matrix $HC/HG002/porec_output/porec.mcool --resolution 20000 --organism human --sample HG002 \
  --hap-map "1:PATERNAL,2:MATERNAL" --output-prefix $O/regression_HG002_porec_20000bp
cmp $O/regression_HG002_porec_20000bp_seqlevel.tsv $REF && log "regression test passed: identical to $REF"
declare -A MC=([HG002_hic]=$HC/HG002/hicpro_output/cool/HG002.mcool [HG002_porec]=$HC/HG002/porec_output/porec.mcool
  [HG002_cifi]=$HC/HG002/cifi_output/cifi.mcool [CHM13_hic]=$HC/CHM13/hicpro_output/cool/CHM13.mcool)
declare -A SM=([HG002_hic]=HG002 [HG002_porec]=HG002_porec [HG002_cifi]=HG002_cifi [CHM13_hic]=CHM13)
for k in HG002_hic HG002_porec HG002_cifi CHM13_hic; do
  g=${k%%_*}; F=$HC/$g/$g.fa.gz.fai; HM=$([ $g = CHM13 ] && echo "0:" || echo "1:PATERNAL,2:MATERNAL")
  pids=""
  for r in 50000 20000; do
    log "$k $r: contact statistics"
    SIM_TSV=$SIM PHR_TSV=$CALLS ARM_DIST=$O/arm_dist_matrix.tsv bash $SD/contact_stats.sbatch --sample ${SM[$k]} --matrix ${MC[$k]} --resolution $r --fai $F --out $O/stats/${k}_$r & pids="$pids $!"
    log "$k $r: per-pair table"
    $PY $SEQ --similarity $SIM --fai $FAI --matrix ${MC[$k]} --resolution $r --organism human --sample $g --hap-map "$HM" --output-prefix $O/seqlevel/${k}_${r}bp & pids="$pids $!"
  done
  for p in $pids; do wait $p; done  # each wait returns that process's status, so set -e stops on a failure
done
for f in $O/stats/*/*_global_test.tsv; do log "$f: $(tr '\n' ' ' < $f)"; done
ls -la $O $O/stats $O/seqlevel
log "done: $O"
