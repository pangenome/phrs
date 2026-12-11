#!/bin/bash
#SBATCH -p workers,tux -c 2 --mem 4G -t 4:00:00 --exclude octopus07
# Lost-part check of the 5 Mb completion run (array 2973097 + lambda01 top-down runner) with lost_parts_check.sh.
# One log per task: the lambda01 log for the tasks lambda01 wrote (17358-17684, its log ends with "done:"), else the Slurm log.
# Usage: sbatch -o OUT/lost_parts.%j.log oth_lost_parts.sbatch LOGDIR CHECK_SCRIPT OUT
set -euxo pipefail
L=$1; C=$2; O=$3
echo "$(date) start on $(hostname)"
for t in $(seq 1 17684); do
  if [ -e $L/oth.lambda01_$t.log ] && grep -q "\] done: [0-9]* records" $L/oth.lambda01_$t.log; then echo $L/oth.lambda01_$t.log; else echo $L/oth.2973097_$t.log; fi
done > $O/lost_parts.logs.txt
echo "logs $(wc -l < $O/lost_parts.logs.txt), from lambda01 $(awk "/lambda01/{n++} END{print n+0}" $O/lost_parts.logs.txt)"
echo "logs without a done line: $(xargs grep -L '\] done: [0-9]* records' < $O/lost_parts.logs.txt | tee $O/lost_parts.no_done.txt | wc -l)"
xargs bash $C < $O/lost_parts.logs.txt > $O/lost_parts.out
cat $O/lost_parts.out | head -50
echo "$(date) end"
