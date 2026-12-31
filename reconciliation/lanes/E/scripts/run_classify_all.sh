#!/bin/bash
# Run classify_mouse_map.py on the 8 mouse maps and the true-contact simulation, in parallel.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p work
printf "%s\n" leptotene_rep1 leptotene_rep2 zygotene_rep1 zygotene_rep2 pachytene_rep1 pachytene_rep2 diplotene_rep1 diplotene_rep2 mousetrue72 \
  | xargs -P 9 -I{} sh -c 'python3 scripts/classify_mouse_map.py {} work/{}.json 2> work/{}.log'
echo done
