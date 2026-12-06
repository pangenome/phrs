#!/bin/bash
# Regression of flank5mb_wfmash_split.sbatch --queries: one target run with the original call (no -F) and --queries = the KEEP
# 5 Mb names must give the records of the original 5 Mb PAF (allvsall5mb) whose query is in that list, sorted line by line,
# apart from the ch:Z: tag (wfmash chain counter, differs between runs).
# usage: regress_queries.sh NEW_PAF_GZ OLD_PAF_GZ QUERIES_TXT
set -euo pipefail
zcat $2 | awk -F'\t' 'NR == FNR {k[$1]; next} $1 in k' $3 - | sed -E 's/\tch:Z:[^\t]*//' | sort > /tmp/guarracino.rq.old; zcat $1 | sed -E 's/\tch:Z:[^\t]*//' | sort > /tmp/guarracino.rq.new
echo "old $(wc -l < /tmp/guarracino.rq.old) new $(wc -l < /tmp/guarracino.rq.new) only_old $(comm -23 /tmp/guarracino.rq.old /tmp/guarracino.rq.new | wc -l) only_new $(comm -13 /tmp/guarracino.rq.old /tmp/guarracino.rq.new | wc -l)"
