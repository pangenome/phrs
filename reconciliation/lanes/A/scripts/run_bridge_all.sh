#!/bin/bash
set -e
cd /home/erikg/phrs/reconciliation/lanes/A
for G in CHM13 HG002; do
  for R in 50000 20000 10000; do
    echo "[$(date -Is)] $G $R"
    python3 scripts/02_bridge.py --genome $G --res $R --armsets 0,1,2,3,4 --out tables/bridge_${G}_${R}.tsv > logs_02_${G}_${R}.txt 2>&1
    echo "[$(date -Is)] done $G $R"
  done
done
echo ALL_DONE
