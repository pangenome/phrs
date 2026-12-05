#!/bin/bash

# Input parameters
INPUT_DIR="$1"
OUTPUT_PREFIX="$2"
QUERY_PARAMS="$3"
CHROM_ALIAS="$4"
NCPUS="$5"

# Validate required parameters
if [ -z "$INPUT_DIR" ] || [ -z "$OUTPUT_PREFIX" ] || [ -z "$QUERY_PARAMS" ] || [ -z "$CHROM_ALIAS" ] || [ -z "$NCPUS" ]; then
    echo "Usage: $0 <INPUT_DIR> <OUTPUT_PREFIX> <QUERY_PARAMS> <CHROM_ALIAS> <NCPUS>"
    echo ""
    echo "Arguments:"
    echo "  INPUT_DIR      : Directory containing *.paf.gz files"
    echo "  OUTPUT_PREFIX  : Prefix for output file"
    echo "  QUERY_PARAMS   : Query parameters string (used in output filename)"
    echo "  CHROM_ALIAS    : Path to chromosome alias file"
    echo "  NCPUS          : Number of parallel processes"
    echo ""
    echo "Example:"
    echo "  $0 /data/dir/coverage/hprc25272/impg-query-output_w1kb-xm5-id098-l800 \\"
    echo "     hprc25272.CHM13 \\"
    echo "     w1kb-xm5-id098-l800 \\"
    echo "     hprcv2.chromAlias.txt \\"
    echo "     48"
    exit 1
fi

OUTPUT_FILE="${OUTPUT_PREFIX}.${QUERY_PARAMS}.tsv.gz"

# Check if input directory exists
if [ ! -d "$INPUT_DIR" ]; then
    echo "Error: Input directory does not exist: $INPUT_DIR"
    exit 1
fi

# Check if chromosome alias file exists
if [ ! -f "$CHROM_ALIAS" ]; then
    echo "Error: Chromosome alias file does not exist: $CHROM_ALIAS"
    exit 1
fi

echo "Processing PAF files from: $INPUT_DIR"
echo "Using $NCPUS CPUs"
echo "Output: $OUTPUT_FILE"

# Collect statistics
(echo -e "chrom\tstart\tend\tnum_alignments\tnum_alignments_merged\tnum_haplotypes\tnum_samples\tchroms-num_haplotypes\tchroms-avg_identity"; \
find "$INPUT_DIR" -name "*.paf.gz" | sort -T $TMPD -V | \
parallel -j "$NCPUS" '
  name=$(basename {} .paf.gz)
  IFS="_" read -r chrom start end <<< "$name"
  
  # Store in temp file to avoid echo issues
  zcat {} | cut -f 1,3,4 | sort -T $TMPD -k1,1 -k2,2n | bedtools merge > $TMPD/merged_$$.tmp
  
  num_alignments=$(zcat {} | wc -l)
  num_alignments_merged=$(cat $TMPD/merged_$$.tmp | wc -l)
  num_haplotypes=$(cut -f1,2 -d"#" $TMPD/merged_$$.tmp | sort -T $TMPD -u | wc -l)
  num_samples=$(cut -f1 -d"#" $TMPD/merged_$$.tmp | sort -T $TMPD -u | wc -l)
  
  haplotypes=$(cut -f1 $TMPD/merged_$$.tmp | sort -T $TMPD -u | \
    join -1 1 -2 1 - <(sort -k1,1 '"$CHROM_ALIAS"') | \
    awk '\''{split($1, a, "#"); print a[1]"#"a[2]"\t"$2}'\'' | \
    sort -u | \
    cut -f2 | sort -V | uniq -c | \
    awk '\''{print $2"-"$1}'\'' | paste -sd ",")

  chrom_identities=$(zcat {} | awk '\''{
    for(i=1; i<=NF; i++) {
        if($i ~ /^gi:f:/) {
        split($i, a, ":");
        print $1"\t"a[3];
        break;
        }
    }
    }'\'' | \
    sort -T $TMPD -k1,1 | \
    join -1 1 -2 1 - <(sort -k1,1 '"$CHROM_ALIAS"') | \
    awk '\''{print $3"\t"$2}'\'' | \
    awk '\''{
        sum[$1] += $2;
        count[$1]++;
    } END {
        for(chrom in sum) {
        print chrom"\t"sum[chrom]/count[chrom];
        }
    }'\'' | \
    sort -V | \
    awk '\''{printf "%s-%f,", $1, $2}'\'' | \
    sed '\''s/,$//'\''
    )

  echo -e "$chrom\t$start\t$end\t$num_alignments\t$num_alignments_merged\t$num_haplotypes\t$num_samples\t$haplotypes\t$chrom_identities"
  rm -f $TMPD/merged_$$.tmp
' | sort -T $TMPD -V) | pigz -9 > "$OUTPUT_FILE"

echo "Processing complete. Output saved to: $OUTPUT_FILE"
