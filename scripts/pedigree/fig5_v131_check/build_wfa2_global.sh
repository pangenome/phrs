#!/bin/bash
# Build wfa2_global (WFA2-lib 49c255d from the wfmash checkout used by pggb) into scripts_tmp/wfa2-49c255d; run on octopus01.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; W=/moosefs/guarracino/pggb_wfmash023/wfmash/deps/WFA2-lib; O=$D/scripts_tmp/wfa2-49c255d
[ "$(git -C $W log -1 --format=%h)" = 49c255d ] || { echo "ERROR WFA2-lib is not at 49c255d"; exit 1; }
mkdir -p $O
gcc -O3 -std=gnu11 -I $W $W/alignment/*.c $W/system/*.c $W/utils/*.c $W/wavefront/*.c $D/scripts_tmp/wfa2_global.c -o $O/wfa2_global -lm -lpthread -fopenmp
echo "built $O/wfa2_global"
