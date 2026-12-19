#!/bin/bash
# Donor, junction, read support and inheritance of the two TUBB8 conversion cases and the GENECONV event count (paper paragraph "Gene conversion"), every number from a saved table.
# Cases: HG01884 maternal 18p (HG01884#2#CM086429.1, window 4,866-504,865) ends in 10p-type sequence, junction at contig 42,937-43,069
#        HG03239 maternal 10p (HG03239#2#CM088765.1, window 12,821-512,820) carries a tract at contig 52,472-52,655
# Trios (1000 Genomes ped file ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt):
#   HG01884 child, father HG01885, mother HG01956. HG03239 child, father HG03237, mother HG03238.
# Cluster jobs (octopus01, scripts copied to /moosefs/guarracino/HPRCv2/PHR_III/conversion/proof_tubb8/scripts/, outputs under the same folder):
#   sbatch scripts/proof_tubb8_align.sbatch           minimap2 2.30 of three segments against all 18,794 flanks -> paf/{A_long,A_tract,B_long}.paf.gz
#   sbatch scripts/proof_tubb8_kmers_v2.sbatch        (repo file scripts/conversion/proof_tubb8_kmers.sbatch) k-mer sets spec, A, B, L, R and their carriers -> kmers_v2/ (L and R of this run are superseded by kmers_v4)
#   sbatch scripts/proof_tubb8_kmers_junction_v4.sbatch  (repo file scripts/conversion/proof_tubb8_kmers_junction.sbatch) k-mer sets L and R over the junction sites and their carriers among 10p and 18p windows -> kmers_v4/
# usage: make_homogenization_proof.sh STAGE STEP
#   fetch   HiFi and ONT reads (HPRC release-2 Flagger BAMs) and the maternal assembly of both cases, HTTPS ranges, 1-120 kb of the contig
#   g1k     1000 Genomes 30x reads of the six people at GRCh38 chr10 and chr18, 1-300 kb, HTTPS ranges
#   pull    copy the cluster outputs, the keep list, the windows and the GENECONV alignments into STAGE (needs ssh octopus01)
#   tables  alignment tables (donor, junction), per-read alleles, GENECONV events, k-mer carriers -> data/audit_sources/homogenization/
#   reads   read_support_region.py on the HiFi and ONT BAMs
#   kmers   junction_kmers.py count and cooccur on the 1000 Genomes reads with the k-mer sets
#   manifest  rows for MANIFEST.tsv
set -euxo pipefail
STAGE=$1; STEP=$2
ROOT=$(cd "$(dirname "$0")/../../.." && pwd); OUT=$ROOT/data/audit_sources/homogenization; C=$ROOT/scripts/conversion
HPRC=https://s3-us-west-2.amazonaws.com/human-pangenomics
QC=$HPRC/submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC
G=https://1000genomes.s3.amazonaws.com; REF=$G/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa; S=$G/1000G_2504_high_coverage
log() { echo "[$(date '+%F %T %Z')] $*"; }
mkdir -p "$STAGE" "$OUT"; cd "$STAGE"
log "step $STEP stage $STAGE samtools $(samtools --version | head -1) pysam $(python3 -c 'import pysam; print(pysam.__version__)')"
case $STEP in
fetch)
  # sample, maternal contig, HiFi BAM name, ONT BAM name
  while read -r s c hifi ont; do
    mkdir -p $s; R="$s#2#$c:1-120000"
    for t in hifi:$hifi ont:$ont; do
      k=${t%%:*}; b=${t#*:}; log "$s $k BAM $QC/$s/hprc_r2/assembly_qc/read_alignments/$k/$b region $R"
      samtools view -b -o $s/$k.region.bam $QC/$s/hprc_r2/assembly_qc/read_alignments/$k/$b "$R"; samtools index $s/$k.region.bam
      log "$s $k: $(samtools view -c $s/$k.region.bam) records, $(samtools view $s/$k.region.bam | cut -f1 | sort -u | wc -l) reads"
    done
    log "$s maternal assembly $R"; samtools faidx $HPRC/working/HPRC/$s/assemblies/release2/${s}_mat_hprc_r2_v1.0.1.fa.gz "$R" > $s/mat.fa; samtools faidx $s/mat.fa
  done <<'EOF'
HG01884 CM086429.1 HG01884.hifi_minimap2_2.28.corrected.bam HG01884.R941_minimap2_2.28.corrected.bam
HG03239 CM088765.1 HG03239.hifi_DC_minimap2_2.28.corrected.bam HG03239.R941_minimap2_2.28.corrected.bam
EOF
  ;;
g1k)
  mkdir -p g1k
  while read -r id path; do
    log "1000G $id $S/$path chr10 and chr18 1-300 kb"
    samtools view -T $REF -b -o g1k/$id.sub.bam $S/$path chr18:1-300000 chr10:1-300000; samtools index g1k/$id.sub.bam
    log "$id: $(samtools view -c g1k/$id.sub.bam) records"
  done <<'EOF'
HG01884 additional_698_related/data/ERR3988940/HG01884.final.cram
HG01885 data/ERR3242191/HG01885.final.cram
HG01956 data/ERR3242192/HG01956.final.cram
HG03239 additional_698_related/data/ERR3989139/HG03239.final.cram
HG03237 data/ERR3242830/HG03237.final.cram
HG03238 data/ERR3242831/HG03238.final.cram
EOF
  ;;
reads)
  # junction of HG01884 (last 10p-type site 42,937, first 18p-type site 43,069) and tract of HG03239 (52,472-52,655), 0-based start
  python3 $C/read_support_region.py --bam HG01884/hifi.region.bam HG01884/ont.region.bam --fasta HG01884/mat.fa --contig "HG01884#2#CM086429.1" --start 42936 --end 43069 > $OUT/read_support_hg01884_junction.tsv
  python3 $C/read_support_region.py --bam HG03239/hifi.region.bam HG03239/ont.region.bam --fasta HG03239/mat.fa --contig "HG03239#2#CM088765.1" --start 52471 --end 52655 > $OUT/read_support_hg03239_tract.tsv
  ;;
kmers)
  # k-mer sets (junction_kmers.py specific on the cluster): spec, A, B from kmers_v2, L and R from kmers_v4
  K2=$STAGE/kmers_v2; K4=$STAGE/kmers_v4
  for f in spec_hg01884:$K2 A_hg03239:$K2 B_hg03239:$K2 L_hg01884:$K4 R_hg01884:$K4; do cp ${f#*:}/${f%%:*}.tsv $OUT/kmers_set_${f%%:*}.tsv; done
  python3 $C/junction_kmers.py count --kmers $K2/spec_hg01884.tsv --reads g1k/HG01884.sub.bam g1k/HG01956.sub.bam g1k/HG01885.sub.bam --out $OUT/kmers_count_hg01884_specific.tsv
  # fragments with an L and an R k-mer: all of them, and only those within 450 bp of the junction (L k-mers starting at contig 42,781 or later, R k-mers starting at 43,230 or earlier; k-mer offsets are from the query starts 42,357 and 43,039)
  awk -F'\t' 'NR==1 || $2 >= 424' $K4/L_hg01884.tsv > $STAGE/L_near.tsv; awk -F'\t' 'NR==1 || $2 <= 191' $K4/R_hg01884.tsv > $STAGE/R_near.tsv; wc -l $STAGE/L_near.tsv $STAGE/R_near.tsv
  for t in ":$K4/L_hg01884.tsv:$K4/R_hg01884.tsv" "_near:$STAGE/L_near.tsv:$STAGE/R_near.tsv"; do IFS=: read -r n a b <<< "$t"
    python3 $C/junction_kmers.py cooccur --kmers-a $a --kmers-b $b --reads g1k/HG01884.sub.bam g1k/HG01956.sub.bam g1k/HG01885.sub.bam --out $OUT/kmers_cooccur_hg01884_junction$n.tsv; done
  # one row per fragment with an L and an R k-mer, with the chromosomes the reads map to and the distance between the nearest k-mers
  python3 -I $C/proof_tubb8_junction_fragments.py $K4/L_hg01884.tsv $K4/R_hg01884.tsv $OUT/kmers_junction_fragments_hg01884.tsv child=g1k/HG01884.sub.bam mother=g1k/HG01956.sub.bam father=g1k/HG01885.sub.bam
  python3 $C/junction_kmers.py count --kmers $K2/A_hg03239.tsv --reads g1k/HG03239.sub.bam g1k/HG03238.sub.bam g1k/HG03237.sub.bam --out $OUT/kmers_count_hg03239_tract.tsv
  python3 $C/junction_kmers.py cooccur --kmers-a $K2/A_hg03239.tsv --kmers-b $K2/B_hg03239.tsv --reads g1k/HG03239.sub.bam g1k/HG03238.sub.bam g1k/HG03237.sub.bam --out $OUT/kmers_cooccur_hg03239_tract.tsv
  ;;
pull)
  O=octopus01:/moosefs/guarracino/HPRCv2/PHR_III/conversion/proof_tubb8; PH=/moosefs/guarracino/HPRCv2/PHR_III; RMD=$PH/hprc_repeatmasker
  mkdir -p paf ref kmers_v2 kmers_v4 msa
  scp -q $O/paf/*.paf.gz paf/; scp -q $O/ref/*.fa ref/; scp -q "$O/kmers_v2/*" kmers_v2/; scp -q "$O/kmers_v4/*" kmers_v4/; scp -q octopus01:$PH/pggb_final33/keep18794.txt .
  for m in SEPTIN14_f8192_units TUBB8_TUBB8B_f8192_units; do scp -q octopus01:$PH/final33_reruns/gcall/final/msa/$m.fa octopus01:$PH/final33_reruns/gcall/final/msa/$m.tsv msa/; done
  ssh octopus01 "python3 - $PH/hprcv2.1Mb.telo_500kb_trimmed.fa.gz 'HG03239#2#CM088765.1:12821-512820_chr10_parm,HG03239#1#CM088751.1:6659-506658_chr10_parm,HG03239#1#JBHIHS010000045.1:8277-508276_chr18_parm,HG03239#2#JBHIHT010000046.1:9822-509821_chr18_parm,HG01884#2#CM086429.1:4866-504865_chr18_parm,HG02145#1#CM099669.1:242168779-242668778_chr2_qarm,HG02055#1#CM092206.1:240710881-241210880_chr2_qarm'" < $ROOT/scripts/ci/audit_groups/make_homogenization_fetch_windows.py > windows.fa
  # reference segments (contig coordinates, 1-based inclusive) are slices of the windows and must equal the files the cluster jobs used
  python3 - <<'PY'
import hashlib
d, n = {}, None
for l in open("windows.fa"):
    l = l.rstrip()
    if l[0] == ">": n = l[1:]; d[n] = ""
    else: d[n] += l
for lab, w, ws, a, b, f in (("HG03239#2#CM088765.1:40000-70000", "HG03239#2#CM088765.1:12821-512820_chr10_parm", 12821, 40000, 70000, "A_long"), ("HG03239#2#CM088765.1:52300-52800", "HG03239#2#CM088765.1:12821-512820_chr10_parm", 12821, 52300, 52800, "A_tract"), ("HG01884#2#CM086429.1:4866-70000", "HG01884#2#CM086429.1:4866-504865_chr18_parm", 4866, 4866, 70000, "B_long")):
    s = f">{lab}\n{d[w][a - ws:b - ws + 1]}\n"; assert s == open(f"ref/ref_{f}.fa").read(), f; print(f, "reference segment equals the cluster file", hashlib.md5(s.encode()).hexdigest())
PY
  # RepeatMasker rows of the two SEPTIN14 copies and the TUBB8B annotation at the junction
  { ssh octopus01 "zcat $RMD/HG02145_hap1.RepeatMasker.bed.gz | awk -F'\t' '\$1==\"HG02145#1#CM099669.1\" && \$3>242604000 && \$2<242611000' | cut -f1-8"; ssh octopus01 "zcat $RMD/HG02055_hap1.RepeatMasker.bed.gz | awk -F'\t' '\$1==\"HG02055#1#CM092206.1\" && \$3>241152000 && \$2<241159000' | cut -f1-8"; } > $OUT/septin14_repeatmasker_rows.tsv
  ssh octopus01 "zcat $RMD/HG01884_hap2.RepeatMasker.bed.gz | awk -F'\t' '\$1==\"HG01884#2#CM086429.1\" && \$2<6000' | cut -f1-8" > $OUT/tubb8_hg01884_18p_start_repeatmasker.tsv
  for t in "HG01884:HG01884#2#CM086429.1:42937:43069:tubb8_hg01884_junction_annotation" "HG03239:HG03239#2#CM088765.1:52472:52531:tubb8_hg03239_tract_annotation"; do IFS=: read -r smp ctg a b nm <<< "$t"
  ssh octopus01 "zcat $PH/hprc_annotations/${smp}_hap2.gff3.gz | grep -v '^#' | awk -F'\t' '\$1==\"$ctg\" && \$4<=$b && \$5>=$a && (\$3==\"gene\" || \$3==\"mRNA\" || \$3==\"transcript\" || \$3==\"exon\" || \$3==\"CDS\")' | cut -f1,3,4,5,7,9" | python3 -c "
import sys
print('contig\tfeature\tstart\tend\tstrand\tid\tparent\tgene_name\tproduct_or_tag')
for l in sys.stdin:
    c = l.rstrip('\n').split('\t'); a = dict(x.split('=', 1) for x in c[5].split(';') if '=' in x)
    print('\t'.join([c[0], c[1], c[2], c[3], c[4], a.get('ID', ''), a.get('Parent', ''), a.get('gene_name', a.get('gene', '')), (a.get('tag', '') + ' ' + a.get('product', '')).strip()]))
" > $OUT/$nm.tsv; done
  ;;
tables)
  T=$C/proof_tubb8_tables.py; M1=HG03239#2#CM088765.1:12821-512820_chr10_parm; M2=HG01884#2#CM086429.1:4866-504865_chr18_parm
  python3 -I $T donor paf/A_long.paf.gz paf/A_tract.paf.gz keep18794.txt ref/ref_A_long.fa $OUT
  python3 -I $T junction paf/B_long.paf.gz keep18794.txt ref/ref_B_long.fa $OUT
  python3 -I $C/proof_tubb8_site_reads.py tract HG03239/hifi.region.bam HG03239/ont.region.bam --out $OUT/read_sites_hg03239_tract.tsv
  python3 -I $C/proof_tubb8_site_reads.py junction $OUT/tubb8_hg01884_18p_diagnostic_sites.tsv HG01884/hifi.region.bam HG01884/ont.region.bam --out $OUT/read_sites_hg01884_junction.tsv
  python3 -I $C/proof_tubb8_events.py $OUT msa windows.fa $OUT/septin14_repeatmasker_rows.tsv $OUT
  S=$C/proof_tubb8_carriers_summary.py
  python3 -I $S kmers_v2/carriers_all.flank.tsv "$M1" "$M2" $OUT/kmers_carriers_all_flanks.tsv
  python3 -I $S kmers_v4/carriers_1018.flank.tsv "$M1" "$M2" $OUT/kmers_carriers_junction_10p_18p.tsv
  ;;
manifest)
  # one MANIFEST.tsv row per file of this script: file, origin, md5 of the origin (name=md5; for a BAM the md5 of its samtools view records), how
  python3 - "$STAGE" "$OUT" "$HPRC" "$QC" "$S" <<'PY'
import hashlib, re, subprocess, sys
from pathlib import Path
st, out, hprc, qc, s1k = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
O = "octopus01:/moosefs/guarracino/HPRCv2/PHR_III/conversion/proof_tubb8"
fm = lambda p: hashlib.md5(Path(p).read_bytes()).hexdigest()
bm = lambda p: hashlib.md5(subprocess.run(["samtools", "view", str(p)], capture_output=True, check=True).stdout).hexdigest()
paf = lambda n: f"{O}/paf/{n}.paf.gz={fm(st / 'paf' / (n + '.paf.gz'))}"; keep = f"octopus01:/moosefs/guarracino/HPRCv2/PHR_III/pggb_final33/keep18794.txt={fm(st / 'keep18794.txt')}"
bam = lambda s, k: f"{qc}/{s}/hprc_r2/assembly_qc/read_alignments/{k}/ (region 1-120000 of the maternal contig)={bm(st / s / (k + '.region.bam'))}"
asm = lambda s: f"{hprc}/working/HPRC/{s}/assemblies/release2/{s}_mat_hprc_r2_v1.0.1.fa.gz (region 1-120000)={fm(st / s / 'mat.fa')}"
g1k = lambda ids: "; ".join(f"1000G {i} CRAM chr10 and chr18 1-300000 (samtools view records)={bm(st / 'g1k' / (i + '.sub.bam'))}" for i in ids)
km = lambda v, n: f"{O}/{v}/{n}={fm(st / v / n)}"
R = [("tubb8_hg03239_tract_copies.tsv.xz", [paf("A_long"), keep], "per flank (final set 18,794) the best minimap2 2.30 -x asm20 -c --eqx --cs record of the flank against the maternal HG03239 10p contig 40,000-70,000 that covers the 9 tract sites: arm, strand, span, identity, bases at the 9 sites, differences in the tract and in 472 bp on each side, exact run, xz -9e"),
     ("tubb8_hg03239_tract_arm_summary.tsv", [paf("A_long"), keep], "per arm: flanks, flanks with a copy over the 9 sites, flanks carrying the tract alleles at 9, 8 (sites 1 to 8) and 6 (sites 1 to 6) sites, medians of the differences"),
     ("tubb8_hg03239_tract_haplotypes.tsv", [paf("A_long"), keep], "count of every 9-site haplotype per arm (the self flank left out)"),
     ("tubb8_hg03239_tract_sites.tsv", [paf("A_tract"), keep], "per arm and site: flanks covering the site (minimap2 of contig 52,300-52,800), flanks with the tract allele, allele counts"),
     ("tubb8_hg01884_18p_bins.tsv", [paf("B_long"), keep], "per 2 kb bin of the maternal HG01884 18p contig 4,866-70,000 and arm: flanks covering 90% of the bin, fewest and median differences (mismatches, indels) of the best record per flank"),
     ("tubb8_hg01884_18p_bin_nearest.tsv", [paf("B_long"), keep], "per 2 kb bin: fewest differences to a 10p flank, to an 18p flank and to any other arm, nearest arms, call"),
     ("tubb8_hg01884_18p_diagnostic_sites.tsv", [paf("B_long"), keep], "sites where the major allele of the 10p flanks (>= 0.9, >= 20 flanks) differs from the major allele of the 18p flanks (>= 0.9, >= 20 flanks), base of the maternal HG01884 18p and call, share of other arms with the 10p allele (covering flanks)"),
     ("tubb8_hg01884_junction_annotation.tsv", [f"octopus01:/moosefs/guarracino/HPRCv2/PHR_III/hprc_annotations/HG01884_hap2.gff3.gz (Liftoff of RefSeq)"], "gene, transcript, exon and CDS features that overlap contig 42,937-43,069 of HG01884#2#CM086429.1, columns 1, 3, 4, 5, 7, 9 of the GFF3 (ID, Parent, gene_name, tag, product)"),
     ("tubb8_hg01884_18p_start_repeatmasker.tsv", ["octopus01:" + "/moosefs/guarracino/HPRCv2/PHR_III" + "/hprc_repeatmasker/HG01884_hap2.RepeatMasker.bed.gz"], "columns 1-8 of the RepeatMasker rows that start before contig position 6,000 on HG01884#2#CM086429.1 (telomere repeat 14-4,865, the window starts at 4,866)"),
     ("tubb8_hg03239_tract_annotation.tsv", ["octopus01:/moosefs/guarracino/HPRCv2/PHR_III/hprc_annotations/HG03239_hap2.gff3.gz"], "gene, transcript, exon and CDS features that overlap contig 52,472-52,531 of HG03239#2#CM088765.1, columns 1, 3, 4, 5, 7, 9 of the GFF3"),
     ("read_support_hg01884_junction.tsv", [bam("HG01884", "hifi"), bam("HG01884", "ont"), asm("HG01884")], "read_support_region.py --start 42936 --end 43069 (0-based, contig 42,937-43,069), pad 3000, flank 10000, MAPQ >= 20"),
     ("read_support_hg03239_tract.tsv", [bam("HG03239", "hifi"), bam("HG03239", "ont"), asm("HG03239")], "read_support_region.py --start 52471 --end 52655 (0-based, contig 52,472-52,655), pad 3000, flank 10000, MAPQ >= 20"),
     ("read_sites_hg01884_junction.tsv", [bam("HG01884", "hifi"), bam("HG01884", "ont"), "tubb8_hg01884_18p_diagnostic_sites.tsv"], "proof_tubb8_site_reads.py junction: per read spanning contig 42,937 and 43,069, bases at the 122 diagnostic sites in 39,936-46,069"),
     ("read_sites_hg03239_tract.tsv", [bam("HG03239", "hifi"), bam("HG03239", "ont")], "proof_tubb8_site_reads.py tract: per read covering the 9 tract sites, bases at the 9 sites"),
     ("kmers_set_spec_hg01884.tsv", [km("kmers_v2", "spec_hg01884.tsv")], "junction_kmers.py specific: canonical 31-mers of the maternal HG01884 18p contig 38,000-48,000 absent from the other 887 10p and 18p windows of the final set (proof_tubb8_kmers.sbatch, job 2994661)"),
     ("kmers_set_A_hg03239.tsv", [km("kmers_v2", "A_hg03239.tsv")], "junction_kmers.py specific: canonical 31-mers of the maternal HG03239 10p contig 52,440-52,560 absent from the other 441 10p windows (job 2994661)"),
     ("kmers_set_B_hg03239.tsv", [km("kmers_v2", "B_hg03239.tsv")], "junction_kmers.py specific: canonical 31-mers of the maternal HG03239 10p contig 52,000-52,440 and 52,660-53,100 absent from the 446 18p windows (job 2994661)"),
     ("kmers_set_L_hg01884.tsv", [km("kmers_v4", "L_hg01884.tsv")], "junction_kmers.py specific: canonical 31-mers of the maternal HG01884 18p contig 42,357-42,967 absent from the other 445 18p windows (proof_tubb8_kmers_junction.sbatch, job 2994663)"),
     ("kmers_set_R_hg01884.tsv", [km("kmers_v4", "R_hg01884.tsv")], "junction_kmers.py specific: canonical 31-mers of the maternal HG01884 18p contig 43,039-43,830 absent from the 442 10p windows (job 2994663)"),
     ("kmers_count_hg01884_specific.tsv", [g1k(["HG01884", "HG01956", "HG01885"]), "kmers_set_spec_hg01884.tsv"], "junction_kmers.py count, rows child, mother, father"),
     ("kmers_cooccur_hg01884_junction.tsv", [g1k(["HG01884", "HG01956", "HG01885"]), "kmers_set_L_hg01884.tsv", "kmers_set_R_hg01884.tsv"], "junction_kmers.py cooccur, fragments with an L and an R k-mer, rows child, mother, father"),
     ("kmers_cooccur_hg01884_junction_near.tsv", [g1k(["HG01884", "HG01956", "HG01885"]), "kmers_set_L_hg01884.tsv", "kmers_set_R_hg01884.tsv"], "as above with L k-mers over contig 42,811 or more (query offset >= 424) and R k-mers over 43,230 or less (query offset <= 191)"),
     ("kmers_junction_fragments_hg01884.tsv", [g1k(["HG01884", "HG01956", "HG01885"]), "kmers_set_L_hg01884.tsv", "kmers_set_R_hg01884.tsv"], "proof_tubb8_junction_fragments.py: one row per read pair with an L and an R k-mer, chromosomes of the reads, lowest MAPQ, start of the L k-mer nearest the junction and of the R k-mer nearest, span, tight = L start >= 42,857 and R start <= 43,139"),
     ("kmers_count_hg03239_tract.tsv", [g1k(["HG03239", "HG03238", "HG03237"]), "kmers_set_A_hg03239.tsv"], "junction_kmers.py count, rows child, mother, father"),
     ("kmers_cooccur_hg03239_tract.tsv", [g1k(["HG03239", "HG03238", "HG03237"]), "kmers_set_A_hg03239.tsv", "kmers_set_B_hg03239.tsv"], "junction_kmers.py cooccur, fragments with a tract k-mer (A) and a 10p-type flank k-mer (B), rows child, mother, father"),
     ("kmers_carriers_all_flanks.tsv", [km("kmers_v2", "carriers_all.flank.tsv"), keep], "proof_kmer_carriers.py on all 18,794 flanks, sets A (tract) and spec: flanks per arm that carry all, half or one of the k-mers (both strands)"),
     ("kmers_carriers_junction_10p_18p.tsv", [km("kmers_v4", "carriers_1018.flank.tsv"), keep], "proof_kmer_carriers.py on the 442 10p and 446 18p windows, sets L and R"),
     ("geneconv_events.tsv", ["gc_tubb8, gc_rest and gc_acro summary and fragments tables of this folder"], "proof_tubb8_events.py: events by the counting rule of the Methods per family and level"),
     ("geneconv_event_spans.tsv", ["gc_tubb8 and gc_rest fragments of this folder", f"{O}/../final33_reruns/gcall/final/msa/{{SEPTIN14,TUBB8_TUBB8B}}_f8192_units.fa and .tsv", "septin14_repeatmasker_rows.tsv"], "proof_tubb8_events.py: contig span of the fragments of the converted copies (batch alignment columns searched in the window of the copy) and the RepeatMasker elements in the span"),
     ("septin14_repeatmasker_rows.tsv", ["octopus01:/moosefs/guarracino/HPRCv2/PHR_III/hprc_repeatmasker/HG02145_hap1.RepeatMasker.bed.gz and HG02055_hap1.RepeatMasker.bed.gz"], "columns 1-8 of the rows that overlap contig 242,604,000-242,611,000 (HG02145#1#CM099669.1) and 241,152,000-241,159,000 (HG02055#1#CM092206.1)")]
ssh = lambda c: subprocess.run(["ssh", "octopus01", c], capture_output=True, check=True, text=True).stdout
PH = "/moosefs/guarracino/HPRCv2/PHR_III"; gff = f"{PH}/hprc_annotations/HG01884_hap2.gff3.gz"; gff2 = f"{PH}/hprc_annotations/HG03239_hap2.gff3.gz"; rm0 = f"{PH}/hprc_repeatmasker/HG01884_hap2.RepeatMasker.bed.gz"; rm1 = f"{PH}/hprc_repeatmasker/HG02145_hap1.RepeatMasker.bed.gz"; rm2 = f"{PH}/hprc_repeatmasker/HG02055_hap1.RepeatMasker.bed.gz"
msa = [f"{PH}/final33_reruns/gcall/final/msa/{m}_f8192_units.{e}" for m in ("SEPTIN14", "TUBB8_TUBB8B") for e in ("fa", "tsv")]
md = dict(l.split()[::-1] for l in ssh("md5sum " + " ".join([gff, gff2, rm0, rm1, rm2] + msa)).splitlines())
loc = lambda n: f"{n}={fm(out / n)}"
for i, (f, o, how) in enumerate(R):
    o = [x.replace(f"octopus01:{gff} (Liftoff of RefSeq)", f"octopus01:{gff} (Liftoff of RefSeq)={md[gff]}").replace("octopus01:" + PH + "/hprc_repeatmasker/HG02145_hap1.RepeatMasker.bed.gz and HG02055_hap1.RepeatMasker.bed.gz", f"octopus01:{rm1}={md[rm1]} + octopus01:{rm2}={md[rm2]}") for x in o]
    o = [x + "=" + md[gff2] if x == "octopus01:" + gff2 else x + "=" + md[rm0] if x == "octopus01:" + rm0 else x for x in o]
    o = [x if not x.startswith("gc_tubb8, gc_rest") else " + ".join(loc(n) for n in ("gc_tubb8.summary.tsv", "gc_tubb8.fragments.cross_arm.tsv", "gc_rest.summary.tsv", "gc_rest.fragments.cross_arm.tsv", "gc_acro.summary.tsv", "gc_acro.fragments.cross_arm.tsv")) for x in o]
    o = [x if not x.startswith("gc_tubb8 and gc_rest") else loc("gc_tubb8.fragments.cross_arm.tsv") + " + " + loc("gc_rest.fragments.cross_arm.tsv") for x in o]
    o = [x if "{SEPTIN14" not in x else " + ".join(f"octopus01:{m}={md[m]}" for m in msa) for x in o]
    o = [x if x != "septin14_repeatmasker_rows.tsv" and not x.startswith(("tubb8_", "kmers_set")) else loc(x) for x in o]
    R[i] = (f, o, how)
rows = {}
for f, o, how in R:
    os_ = " + ".join(o); mds = re.findall(r"=([0-9a-f]{32})", os_); assert mds, f; rows[f"data/audit_sources/homogenization/{f}"] = (os_, "; ".join(mds), how)
mf = out / "MANIFEST.tsv"; keep_rows = [l for l in mf.read_text().splitlines() if l.split("\t")[0] not in rows]
mf.write_text("\n".join(keep_rows + [f"{f}\t{o}\t{m}\t{h}" for f, (o, m, h) in rows.items()]) + "\n"); print(f"{len(rows)} rows added to {mf}")
PY
  ;;
*) log "unknown step $STEP"; exit 1;;
esac
log "step $STEP done"
