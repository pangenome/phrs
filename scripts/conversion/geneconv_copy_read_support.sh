#!/bin/bash
# Long-read support of the copies that GENECONV calls converted, and of the copy before and after each in the same array (controls).
# Reads: HPRC release-2 HiFi and ONT alignments to the same diploid assembly, read over HTTPS (regions only).
# Usage: geneconv_copy_read_support.sh COPIES_TSV WINDOWS_FA OUTDIR
#   COPIES_TSV  family, role (flagged|before|after), copy, window (contig:start-end_arm), copy start and end in the window (0-based)
#   WINDOWS_FA  FASTA of the 500 kb windows (samtools faidx index beside it)
# Output: OUTDIR/<copy>.<tech>.tsv (read_support_region.py) and OUTDIR/log
set -euxo pipefail
T=$1; FA=$2; O=$3; D=$(cd "$(dirname "$0")" && pwd)
S3=https://s3-us-west-2.amazonaws.com/human-pangenomics
QC=submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC
mkdir -p $O; W=$(mktemp -d); cd $W
echo "[$(date '+%F %T %Z')] start: copies $T, windows $FA, out $O, work $W"
while IFS=$'\t' read -r fam role copy win st en; do
    [ "$fam" = family ] && continue
    contig=${win%%:*}; r=${win#*:}; r=${r%%_*}; woff=$((${r%%-*} - 1)); s=${win%%#*}
    a=$((woff + st)); b=$((woff + en)); lo=$((a - 30000)); hi=$((b + 30000))
    [ $((st - 30000)) -ge 0 ] && [ $((en + 30000)) -le 500000 ]
    samtools faidx "$FA" "$win:$((st - 30000 + 1))-$((en + 30000))" | sed "1s/.*/>$contig:$((lo + 1))-$hi/" > a.fa; samtools faidx a.fa
    for tech in hifi ont; do
        keys=$(curl -sf --max-time 120 "$S3?list-type=2&prefix=$QC/$s/hprc_r2/assembly_qc/read_alignments/$tech/" | grep -o '<Key>[^<]*\.bam</Key>' | sed 's/<[^>]*>//g')
        # an individual with two HiFi files (DeepConsensus and not): the DeepConsensus one, as for the individuals with one file
        if [ "$(echo "$keys" | wc -l)" != 1 ]; then echo "[$(date '+%F %T %Z')] $s $tech: several files, keeping the _DC_ one of: $keys"; keys=$(echo "$keys" | grep '_DC_'); fi
        if [ -z "$keys" ] || [ "$(echo "$keys" | wc -l)" != 1 ]; then echo "FATAL: $s $tech: not exactly one BAM"; exit 1; fi
        echo "[$(date '+%F %T %Z')] $fam $role $copy $tech $contig:$a-$b from $keys"
        samtools view -b -o r.bam "$S3/$keys" "$contig:$((lo + 1))-$hi"; samtools index r.bam
        echo "[$(date '+%F %T %Z')] $(samtools view -c r.bam) alignments fetched"
        printf '# %s\t%s\t%s\t%s\t%s:%s-%s\n' $fam $role $copy $tech "$contig" $a $b > $O/$copy.$tech.tsv
        python3 $D/read_support_region.py --bam r.bam --fasta a.fa --contig "$contig" --start $a --end $b --pad 1000 --flank 10000 >> $O/$copy.$tech.tsv
    done
done < $T
echo "[$(date '+%F %T %Z')] done"
