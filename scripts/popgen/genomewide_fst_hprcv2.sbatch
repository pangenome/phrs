#!/usr/bin/env bash
#SBATCH --job-name=gwfst
#SBATCH --partition=allnodes
#SBATCH --exclude=octopus05,octopus06,octopus07
#SBATCH --cpus-per-task=6
#SBATCH --mem=16G
#SBATCH --time=08:00:00
# Genome-wide Hudson F_ST on HPRC v2 (232 labelled individuals) from the MC CHM13 vcfwave VCF, downloaded to node /scratch.
# Outside Slurm (lambda01): FST_DIR=dir SLURM_JOB_ID=tag SLURM_CPUS_PER_TASK=n SCRIPT_DIR=... bash genomewide_fst_hprcv2.sbatch ARGS
# usage: SCRIPT_DIR=... sbatch genomewide_fst_hprcv2.sbatch LABELS_TSV SUBTELO_MATCHED_TSV OUT_TSV OUT_RATIO_TSV
set -euxo pipefail
LABELS=$1; SUBTELO=$2; OUT=$3; RATIO=$4
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
BCF=/gnu/store/zvwhfnbgc70c9kg6apma6qvzfzhyy36l-bcftools-1.21; export BCFTOOLS_PLUGINS=$BCF/libexec/bcftools
TABIX=/gnu/store/62jjawrmpbsvm7zxzkm862jp4d7b5rl4-htslib-1.21/bin/tabix
URL=https://human-pangenomics.s3.amazonaws.com/pangenomes/freeze/release2/minigraph-cactus/hprc-v2.0-mc-chm13.wave.vcf.gz
D=${FST_DIR:-/scratch/guarracino/tmp/phrs_fst}; V=$D/hprc-v2.0-mc-chm13.wave.vcf.gz; W=$D/run.$SLURM_JOB_ID
echo "start $(date '+%F %T %Z') host $(hostname) LABELS $LABELS SUBTELO $SUBTELO OUT $OUT RATIO $RATIO cpus $SLURM_CPUS_PER_TASK"
test ! -e "$OUT"; test ! -e "$RATIO"; mkdir -p "$W"; df -h "$D" | tail -1
for f in "$V:2365870221" "$V.tbi:2257083"; do
  p=${f%:*}; s=${f##*:}
  if [ ! -e "$p" ] || [ "$(stat -c %s "$p")" != "$s" ]; then
    echo "download $(date '+%F %T %Z') ${URL}${p#$V} -> $p"
    curl --fail --silent --show-error --retry 5 -o "$p.part" "${URL}${p#$V}"; mv "$p.part" "$p"
  fi
  echo "size $p $(stat -c %s "$p") expected $s"; test "$(stat -c %s "$p")" = "$s"
done
$TABIX -l "$V" | tee "$W/contigs.txt" | tr '\n' ' '; echo
grep -E '(^|#)chr([1-9]|1[0-9]|2[0-2])$' "$W/contigs.txt" > "$W/autosomes.txt"; echo "autosomes $(wc -l < "$W/autosomes.txt")"; test "$(wc -l < "$W/autosomes.txt")" = 22
$BCF/bin/bcftools query -l "$V" | sort > "$W/vcf_samples.txt"; echo "VCF samples $(wc -l < "$W/vcf_samples.txt")"
tail -n +2 "$LABELS" | cut -f1,3 | sort > "$W/groups.tsv"; echo "labelled samples $(wc -l < "$W/groups.tsv")"; cut -f2 "$W/groups.tsv" | sort | uniq -c
echo "labelled, not in VCF:"; cut -f1 "$W/groups.tsv" | comm -23 - "$W/vcf_samples.txt" | tee "$W/missing.txt"
echo "in VCF, not labelled (excluded):"; cut -f1 "$W/groups.tsv" | comm -13 - "$W/vcf_samples.txt"
# HG00272 (EUR, FIN) is held out of the HPRC v2 MC graph (chrX misassembly; hpp_pangenome_resources README, hprc_intermediate_assembly noteworthy_samples.md)
echo "allowed missing: ${FST_ALLOW_MISSING:=HG00272}"; diff <(tr ' ' '\n' <<< "$FST_ALLOW_MISSING" | sort) "$W/missing.txt"
awk 'NR == FNR {m[$1]; next} !($1 in m)' "$W/missing.txt" "$W/groups.tsv" > "$W/groups.kept.tsv"; mv "$W/groups.kept.tsv" "$W/groups.tsv"; echo "labelled samples used $(wc -l < "$W/groups.tsv")"; cut -f2 "$W/groups.tsv" | sort | uniq -c
Q='%CHROM\t%POS\t%AC_AFR\t%AN_AFR\t%AC_AMR\t%AN_AMR\t%AC_EAS\t%AN_EAS\t%AC_EUR\t%AN_EUR\t%AC_SAS\t%AN_SAS\n'
export V W PY BCF Q SCRIPT_DIR
xargs -P "$SLURM_CPUS_PER_TASK" -I{} bash -c 'set -euo pipefail; c={}; echo "chrom $c start $(date "+%F %T %Z")"
  $BCF/bin/bcftools view -v snps -r "$c" "$V" | $BCF/bin/bcftools +fill-tags -- -S "$W/groups.tsv" -t AC,AN | $BCF/bin/bcftools query -f "$Q" \
  | $PY "$SCRIPT_DIR/genomewide_fst_hprcv2.py" blocks "$c" > "$W/blocks.$c.tsv"; echo "chrom $c end $(date "+%F %T %Z")"' < "$W/autosomes.txt"
$PY "$SCRIPT_DIR/genomewide_fst_hprcv2.py" combine "$W/out.tsv" "$SUBTELO" "$W/ratio.tsv" $(sed "s|^|$W/blocks.|; s|$|.tsv|" "$W/autosomes.txt")
cp "$W/out.tsv" "$OUT"; cp "$W/ratio.tsv" "$RATIO"; cat "$OUT" "$RATIO"
echo "done $(date '+%F %T %Z'); VCF kept at $V for reruns, work dir $W"
