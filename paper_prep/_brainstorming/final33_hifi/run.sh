#!/bin/bash
set -euxo pipefail
T=scripts/conversion/tract_read_support.sh; S=/tmp/claude-1000/s/774553570830/scratchpad/hifi_final
bash $T $S/all.tracts.tsv $S/hprc_idx 20 20261124 singleton $S/bins/singleton
bash $T $S/all.tracts.tsv $S/hprc_idx 10 20261124 shared $S/bins/shared
bash $T $S/sites.sig.as_tracts_full.tsv $S/hprc_idx 20 20261124 singleton $S/sites/singleton
bash $T $S/sites.sig.as_tracts_full.tsv $S/hprc_idx 10 20261124 shared $S/sites/shared
echo ALLDONE
