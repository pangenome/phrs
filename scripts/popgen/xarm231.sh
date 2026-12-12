#!/usr/bin/env bash
# Cross-arm affinity: regression on the freq754 inputs, then the run without HG00272 and CHM13 (1 thread, nice 19, lambda01).
set -euxo pipefail
D=/mnt/nvme3n1/guarracino/phrs_fst/xarm; P=/moosefs/guarracino/HPRCv2/PHR_III/popgen_final33
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3; S=$D/cross_arm_affinity.py
REF_MD5=abd39887118b5c2271db8f182373e314   # affinity.final.freq754.lambda01.tsv
cd $D; md5sum $S
while [ ! -e $D/sim.tsv.gz ]; do sleep 30; done; ls -l $D/sim.tsv.gz
gate() { while true; do c=$(top -b -n 2 -d 5 -u guarracino | awk '/^top -/{n++} n==2 && $1 ~ /^[0-9]+$/ {s+=$9} END {printf "%d", s}'); echo "$(date -u '+%F %T %Z') our %CPU $c"; [ "$c" -le 6300 ] && return; sleep 120; done; }
gate; echo "regression start $(date -u '+%F %T %Z')"
$PY $S $D/sim.tsv.gz $D/arm.arm-leiden.communities.freq754.tsv $D/reg.tsv 2> $D/reg.err
md5sum $D/reg.tsv; test "$(md5sum < $D/reg.tsv | cut -d' ' -f1)" = $REF_MD5; echo "regression byte-identical $(date -u '+%F %T %Z')"
gate; echo "exclusion start $(date -u '+%F %T %Z')"
$PY $S $D/sim.tsv.gz $D/arm.arm-leiden.communities.freq754.tsv $D/x231.tsv HG00272,CHM13 2> $D/x231.err
cut -f9 $D/x231.tsv | sort -u | grep -cvx sample; n=$(awk -F'\t' '$9 == "HG00272" || $9 == "CHM13"' $D/x231.tsv | wc -l); echo "excluded-sample sequences in output: $n"; test "$n" = 0
test ! -e $P/affinity.final.freq754_231x.lambda01.tsv; cp $D/x231.tsv $P/affinity.final.freq754_231x.lambda01.tsv; cp $D/x231.err $P/logs/xarmaff.freq754_231x.lambda01.err; md5sum $D/x231.tsv $P/affinity.final.freq754_231x.lambda01.tsv
echo "done $(date -u '+%F %T %Z')"
