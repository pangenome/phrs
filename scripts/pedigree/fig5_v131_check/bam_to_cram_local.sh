#!/usr/bin/env bash
# BAM -> CRAM 3.1 archive (lossless) on octopus01 itself (no Slurm, no node /scratch), few threads.
# usage (on octopus01, from washu_v131): nohup bash scripts_tmp/bam_to_cram_local.sh LIST THREADS PARALLEL > logs/cram_local.log 2>&1 &
#   LIST: one BAM path per line (relative to washu_v131). THREADS per conversion, PARALLEL conversions at once.
# Step 1 (once): cram_refs/norm_V.PERSON.fa.gz = norm_V/PERSON#1 + #2 as one bgzip FASTA (+ .fai, .gzi); these are the
#   references needed to read the CRAMs. Names and lengths of each BAM's @SQ must equal the reference .fai.
# Step 2 per BAM: samtools view -C (version=3.1, archive) to BAM.cram.part next to the BAM, index, then record count and md5
#   of fields 1-11 (QNAME..QUAL) of BAM and CRAM must agree; only then .part -> .cram. The BAM is not removed.
# A BAM whose .cram exists is skipped (rerunnable). Per BAM one log line VERIFIED or FAILED; exit 1 if any failed.
set -euxo pipefail
cd /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BG=$HOME/.local/bin/bgzip; LIST=$1; T=$2; P=$3
log () { echo "[$(date '+%F %T')] $*"; }
log "list $LIST ($(wc -l < $LIST) BAMs), threads $T, parallel $P, samtools $($S --version | head -1)"
mkdir -p cram_refs
for v in v11 v131; do for p in PAN010 PAN011 PAN027 PAN028; do
  r=cram_refs/norm_$v.$p.fa.gz; [ -s $r.gzi ] && continue
  zcat norm_$v/$p#1.fa.gz norm_$v/$p#2.fa.gz | $BG -@ $T -l 9 > $r.part; mv $r.part $r; $S faidx $r; log "reference $r: $(wc -l < $r.fai) sequences"
done; done
one () {
  set -euo pipefail; B=$1; C=${B%.bam}.cram
  [ -s $C ] && { log "SKIP $B: $C exists"; return 0; }
  v=$(echo $B | grep -oE '\.v(11|131)\.bam$' | sed -E 's/\.(v[0-9]+)\.bam/\1/'); p=$(basename $B | grep -oE 'onPAN0[0-9]+' | sed 's/on//' || true)
  [ -n "$p" ] || p=$(basename $B | cut -d. -f2); R=cram_refs/norm_$v.$p.fa.gz
  cmp <($S view -H $B | awk -F'\t' '/^@SQ/{sub("SN:","",$2); sub("LN:","",$3); print $2"\t"$3}' | sort) <(cut -f1,2 $R.fai | sort) || { log "FAILED $B: @SQ differ from $R"; return 1; }
  t0=$(date +%s); $S view -@ $T -C -T $R --output-fmt-option version=3.1 --output-fmt-option archive -o $C.part $B; $S index $C.part $C.part.crai
  f () { $S view -@ $T -T $R $1 | cut -f1-11 | md5sum | cut -d' ' -f1; }
  nb=$($S view -c -@ $T $B); nc=$($S view -c -@ $T -T $R $C.part); mb=$(f $B); mc=$(f $C.part)
  [ "$nb" = "$nc" ] && [ "$mb" = "$mc" ] || { log "FAILED $B: records $nb/$nc md5 $mb/$mc"; return 1; }
  mv $C.part.crai $C.crai; mv $C.part $C
  log "VERIFIED $B -> $C: records $nb, md5 $mb, BAM $(stat -c %s $B) CRAM $(stat -c %s $C) bytes, $(( $(date +%s) - t0 )) s"
}
export -f one log; export S T
xargs -a $LIST -P $P -I{} bash -c 'one {}'
log "DONE: $(grep -c . $LIST) BAMs in the list"
