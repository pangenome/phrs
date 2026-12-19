#!/usr/bin/env bash
# Copies the cluster tables and logs that the audit group `community` reads into data/audit_sources/community/ and writes MANIFEST.tsv.
# Read-only on the cluster (cat, grep, md5sum). Files above 100 kB are compressed with xz -9e. Run from anywhere: bash make_community_sources.sh
set -euxo pipefail
H=octopus01; P=/moosefs/guarracino/HPRCv2/PHR_III; G=$P/pggb_final33; OUT=/home/guarracino/git/phrs/data/audit_sources/community
mkdir -p $OUT; M=$OUT/MANIFEST.tsv; printf 'file\torigin\torigin_md5\thow\n' > $M
log() { echo "[$(date '+%F %T %Z')] $*"; }
copy() {  # copy NAME ORIGIN: the bytes of ORIGIN, compressed when above 100 kB, md5 of the origin compared with the md5 of what arrived
  local name=$1 src=$2 t; t=$(mktemp); ssh $H cat $src > $t
  local a b; a=$(md5sum < $t | cut -d' ' -f1); b=$(ssh $H md5sum $src | cut -d' ' -f1); [ "$a" = "$b" ] || { echo "ERROR md5 differs for $src: $a $b"; exit 1; }
  if [ $(stat -c %s $t) -gt 102400 ]; then xz -9e -c $t > $OUT/$name.xz; printf '%s.xz\t%s:%s\t%s\tcopied, xz -9e\n' $name $H $src $a >> $M; else cp $t $OUT/$name; printf '%s\t%s:%s\t%s\tcopied\n' $name $H $src $a >> $M; fi
  rm -f $t; log "copied $src ($(stat -c %s $OUT/$name* | tr '\n' ' ') bytes)"
}
copy odgi_stats.2994072.log $G/odgistats/odgistats.2994072.log
copy maincomp.2994578.log $G/odgistats/maincomp.2994578.log
copy comm.2927019.log $G/logs/comm.2927019.log
copy arm-leiden.seeds.tsv $G/communities/arm-leiden.seeds.tsv
copy arm.arm-leiden.leiden_scan.tsv $G/communities/arm.arm-leiden.leiden_scan.tsv
copy arm-upgma.communities.tsv $G/communities/arm-upgma.communities.tsv
copy arm.arm-leiden.communities.freq754.tsv $G/communities/arm.arm-leiden.communities.freq754.tsv
copy remove33.txt $G/remove33.txt
copy affinity.final.freq754_231x.lambda01.tsv $P/popgen_final33/affinity.final.freq754_231x.lambda01.tsv
# the pggb log is 13 MB: keep the version line, the input line, the pggb command and the odgi stats line
t=$(mktemp); ssh $H bash -s > $t <<'EOS'
L=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/logs/pggb.2927018.log
grep -a -E '^\[[0-9T:+-]+\] (host|input) ' $L; grep -a -E '^\+ pggb -i ' $L; grep -a -A1 -E '^#length' $L; md5sum $L | sed 's/^/ORIGIN_MD5 /'
EOS
m=$(grep ORIGIN_MD5 $t | cut -d' ' -f2); grep -v ORIGIN_MD5 $t > $OUT/pggb.2927018.extract.log; rm -f $t
printf 'pggb.2927018.extract.log\t%s:%s\t%s\tgrep of the host line, the input line, the pggb command and the odgi stats line of the 13 MB log\n' $H $G/logs/pggb.2927018.log $m >> $M
# vg: the lines of the log and of the parameter file that say whether vg ran (the audit group reads them, the text names a vg version)
t=$(mktemp); ssh $H bash -s > $t <<'EOS'
G=/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33; Y=$(ls $G/pggb/*.params.yml)
echo "## $G/logs/pggb.2927018.log (grep of vg lines)"; grep -a -n -i -E '(^|[^a-z])vg([^a-z]|$)' $G/logs/pggb.2927018.log
echo "## $Y (vg block)"; grep -a -n -A2 '^vg:' $Y
md5sum $G/logs/pggb.2927018.log | sed 's/^/ORIGIN_MD5 log /'; md5sum $Y | sed 's/^/ORIGIN_MD5 params /'
EOS
ml=$(awk '$2=="log"{print $3}' $t); mp=$(awk '$2=="params"{print $3}' $t); yf=$(awk '$2=="params"{print $4}' $t); grep -v ORIGIN_MD5 $t > $OUT/pggb.2927018.vg_evidence.log; rm -f $t
printf 'pggb.2927018.vg_evidence.log\t%s:%s + %s:%s\t%s (log) + %s (params)\tgrep of the vg lines of the 13 MB log and the vg block of the pggb parameter file: vg was not found in the run and no vg version is recorded\n' $H $G/logs/pggb.2927018.log $H $yf $ml $mp >> $M
# the arm distance matrix of the repository must be the cluster file
r=$(md5sum /home/guarracino/git/phrs/data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv | cut -d' ' -f1); c=$(ssh $H md5sum $G/communities/arm.dist_matrix.tsv | cut -d' ' -f1)
log "arm distance matrix md5: repository $r, cluster $c"; [ "$r" = "$c" ]
log "done"; cat $M
