#!/bin/bash
# Free our node /scratch after the 2026-12-08 survey (code.md). Run on octopus01.
# usage: bash scratch_cleanup.sh --dry-run | --yes
# Lines: NODE PATH [COPY_JOB]. A path with COPY_JOB is deleted only if that scratch_to_moosefs.sbatch job is COMPLETED
# (rsync + size check passed). Paths without a job are copies of moosefs files, rebuildable indexes or temp dirs of finished jobs.
set -euo pipefail
MODE=${1:?--dry-run or --yes}; [ "$MODE" = --dry-run ] || [ "$MODE" = --yes ] || { echo "ERROR mode $MODE"; exit 2; }
T=/scratch/guarracino/tmp/phrs
LIST="tux09 $T/fig1a 2973135
tux09 $T/fig1a_tl 2973143
tux09 $T/survidx
tux09 $T/survold
tux09 $T/fcheck.PAN011.Uea3
octopus02 /scratch/guarracino/pggb_clean28 2973136
octopus02 /scratch/guarracino/pggb_final33 2973137
octopus02 $T/pggb.fRFz
octopus02 $T/simreads.Gpnk
tux06 /scratch/guarracino/pggb_masksattel 2973138
tux06 /scratch/guarracino/pggb_masksattelskip 2973139
tux06 $T/clvote.2927657
tux07 /scratch/guarracino/pggb_masksatelte 2973140
tux07 /scratch/guarracino/pggb_masksatelteskip 2973141
tux07 $T/fcheck.PAN011.rd1y
octopus07 $T/stage5mb"
for n in octopus02 octopus07 octopus08 octopus09 octopus10 octopus11 tux05 tux06 tux07 tux08 tux09; do
  LIST="$LIST
$n $T/flank5mb_stage
$n $T/kall_part_*.msh"; done
TOT=0
while read -r n p j; do
  if [ -n "${j:-}" ]; then s=$(sacct -j $j -X -n -o State | tr -d ' '); [ "$s" = COMPLETED ] || { echo "SKIP $n $p: copy job $j is $s"; continue; }; fi
  kb=$(ssh -n -o ConnectTimeout=10 $n "du -sck $p 2>/dev/null | tail -1 | cut -f1")
  [ "${kb:-0}" -gt 0 ] || { echo "ABSENT $n $p"; continue; }
  TOT=$((TOT + kb)); echo "$MODE $n $p $((kb / 1048576)) GB${j:+ (copy $j COMPLETED)}"
  [ "$MODE" = --yes ] && ssh -n $n "rm -r $p"
done <<< "$LIST"
echo "total $((TOT / 1048576)) GB ($MODE)"
