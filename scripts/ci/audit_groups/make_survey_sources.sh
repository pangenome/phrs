#!/bin/bash
# Compact copies of the cluster tables that scripts/ci/audit_groups/survey.py reads (read-only on octopus01), written to
# data/audit_sources/survey/ with one line per file in MANIFEST.tsv (file, origin, origin_md5, how).
# usage: bash scripts/ci/audit_groups/make_survey_sources.sh
set -euxo pipefail
R=/home/guarracino/git/phrs; O=$R/data/audit_sources/survey; mkdir -p $O; cd $O
P=/moosefs/guarracino/HPRCv2/PHR_III; C=$P/flank5mb/check; M=/moosefs/guarracino/HPRCv2/map-ba8599f934840b4b1a836e83fee938d9c0bc5e77
echo -e "file\torigin\torigin_md5\thow" > MANIFEST.tsv
md5() { ssh octopus01 md5sum "$1" | cut -d' ' -f1; }
add() { echo -e "$1\t$2\t$3\t$4" >> MANIFEST.tsv; }
# 1. copies of cluster files, xz -9e
cp1() {  # $1 name, $2 cluster path
  ssh octopus01 cat "$2" | xz -9e > "$1.xz"; add "$1.xz" "octopus01:$2" "$(md5 "$2")" "copied, xz -9e"; }
cp1 sat1110.calls.tsv $P/flank5mb/sat5mb/F001fixed.f773342.sat1110.calls.tsv
cp1 kmer_kfinal33.call.tsv $P/flank5mb/kmer/kfinal33/run/call.tsv
cp1 survey_sequences.txt $M/sequences.txt
# 2. derived tables
ssh octopus01 "wc -l $M/random_pairs.chm13-grch38-first.txt" > survey_pairs_total_lines.txt
add survey_pairs_total_lines.txt "octopus01:$M/random_pairs.chm13-grch38-first.txt" "$(md5 $M/random_pairs.chm13-grch38-first.txt)" "wc -l of the whole file (all ordered pairs of the sequences)"
ssh octopus01 "head -n 25272 $M/random_pairs.chm13-grch38-first.txt" | xz -9e > survey_pairs_first25272.txt.xz
add survey_pairs_first25272.txt.xz "octopus01:$M/random_pairs.chm13-grch38-first.txt" "$(md5 $M/random_pairs.chm13-grch38-first.txt)" "head -n 25272 (the array 1-25272 of all-vs-all.aln.sh, README step 1), xz -9e"
ssh octopus01 "cut -f1-4 $P/annotations/chm13_sd/chm13v2.0_SD.bed" | xz -9e > chm13v2.0_SD.cols1-4.bed.xz
add chm13v2.0_SD.cols1-4.bed.xz "octopus01:$P/annotations/chm13_sd/chm13v2.0_SD.bed" "$(md5 $P/annotations/chm13_sd/chm13v2.0_SD.bed)" "cut -f1-4 (the only columns scripts/ci/end_concentration_sd_null.py reads), xz -9e"
ssh octopus01 "awk 'NR==FNR{k[\$1];next} \$1 in k{print \$1\"\t\"\$2}' $P/flank5mb/sat5mb/sat5mb.targets.txt $P/flank5mb/hprcv2.telo_5Mb_trimmed.clean28.fa.gz.fai" | xz -9e > sat1110_flank5mb_lengths.tsv.xz
add sat1110_flank5mb_lengths.tsv.xz "octopus01:$P/flank5mb/hprcv2.telo_5Mb_trimmed.clean28.fa.gz.fai + $P/flank5mb/sat5mb/sat5mb.targets.txt" "$(md5 $P/flank5mb/hprcv2.telo_5Mb_trimmed.clean28.fa.gz.fai)" "awk: columns 1-2 of the .fai for the 1,110 flanks of sat5mb.targets.txt, xz -9e"
ssh octopus01 "cut -f1,2 $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai" | xz -9e > telo_500kb_trimmed.fai.cols1-2.tsv.xz
add telo_500kb_trimmed.fai.cols1-2.tsv.xz "octopus01:$P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai" "$(md5 $P/hprcv2.1Mb.telo_500kb_trimmed.fa.gz.fai)" "cut -f1,2, xz -9e"
ssh octopus01 cat $P/pggb_final33/remove33.txt > remove33.txt; add remove33.txt "octopus01:$P/pggb_final33/remove33.txt" "$(md5 $P/pggb_final33/remove33.txt)" copied
ssh octopus01 "ls /moosefs/guarracino/HPRCv2/data/HiC/HG002" > HG002_hic_fastq_list.txt
add HG002_hic_fastq_list.txt "octopus01:/moosefs/guarracino/HPRCv2/data/HiC/HG002" "directory" "ls of the directory (one file name per line)"
ssh octopus01 "/moosefs/guarracino/git/seqtk/seqtk 2>&1 | head -3" > seqtk_version.txt  # the remote pipeline ends with head, so the exit status of seqtk (1 for the usage message) does not stop the script
add seqtk_version.txt "octopus01:/moosefs/guarracino/git/seqtk/seqtk" "$(md5 /moosefs/guarracino/git/seqtk/seqtk)" "first 3 lines of the usage message of the binary (md5 is of the binary)"
ssh octopus01 "grep -a -m1 'impg query' $C/logs/fig1atl10c.2972807.log; sed -n 1,2p $C/logs/fig1atl10c.2972807.log | cut -c1-60; grep -a -m1 'min-transitive-len 10000' $C/logs/fig1atl10c.2972807.log; grep -a -m1 'impg 0' $C/logs/fig1atl10c.2972807.log" > fig1atl10c.2972807.extract.txt
add fig1atl10c.2972807.extract.txt "octopus01:$C/logs/fig1atl10c.2972807.log" "$(md5 $C/logs/fig1atl10c.2972807.log)" "grep of the lines 'TL=10000', the impg query command, 'min-transitive-len 10000' and the impg version"
ssh octopus01 "grep -a -m1 'find-multichr-regions-incremental.py --paf-list' $C/logs/phr500final33.2927016.log | sed 's#/scratch/guarracino/tmp/phrs/phrcall[^ ]*# SCRATCH#g' | cut -c1-900; grep -a -m1 'calls: 18794 sequences' $C/logs/phr500final33.2927016.log; grep -a -m1 'impg 0.4.1' $C/logs/phr500final33.2927016.log | cut -c1-700" > phr500final33.2927016.extract.txt
add phr500final33.2927016.extract.txt "octopus01:$C/logs/phr500final33.2927016.log" "$(md5 $C/logs/phr500final33.2927016.log)" "grep of the caller command line, the calls summary line and the paf-dir line"
# 3. derived by a short python run on the cluster that prints only numbers (stdin script, nothing written on the cluster)
ssh octopus01 python3 - > survlen_records.tsv <<'PY'
import gzip
O = "/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/check/out/survlen/"
alias = dict(l.rstrip("\n").split("\t")[:2] for l in open("/moosefs/guarracino/HPRCv2/coverage/hprc25272-wf/hprcv2.chromAlias.txt"))
print("table\twindow\town_chromosome\tpartner_chromosome\tquery_span_bp\ttarget_span_bp")
for w, own in (("CHM13_0_chr3_0-100000", "chr3"), ("CHM13_0_chr8_146200000-146259331", "chr8")):
    for l in gzip.open(O + "old." + w + ".paf.gz", "rt"):
        f = l.split("\t"); ch = alias[f[0]]
        if ch != own: print(f"old\t{w}\t{own}\t{ch}\t{int(f[3]) - int(f[2])}\t{int(f[8]) - int(f[7])}")
PY
add survlen_records.tsv "octopus01:$C/out/survlen/old.CHM13_0_chr3_0-100000.paf.gz + old.CHM13_0_chr8_146200000-146259331.paf.gz + /moosefs/guarracino/HPRCv2/coverage/hprc25272-wf/hprcv2.chromAlias.txt" "$(md5 $C/out/survlen/old.CHM13_0_chr3_0-100000.paf.gz) $(md5 $C/out/survlen/old.CHM13_0_chr8_146200000-146259331.paf.gz)" "python on the cluster: one row per alignment record of the submitted-figure query (impg 8514a0f, -x -m 5 --min-identity 0.98 --min-transitive-len 50000, no -l) whose contig is on another chromosome than the queried window (alias file), with query and target span"
ssh octopus01 python3 - > chimera_contigs.tsv <<'PY'
import gzip, re, collections
A = "/moosefs/guarracino/HPRCv2/aln-ba8599f934840b4b1a836e83fee938d9c0bc5e77/NA18982_hap1_hprc_r2_v1.0.1-vs-chm13v2.0_maskedY_rCRS.fa.PanSN.p95.Pinf.aln.paf.gz"
T = "/moosefs/pangenomes/HPRCv2/"
print("flank_contig\tcontig_length\tterminal_telomere_end_bp\tn_run_start\tn_run_end\tchm13_chromosome\talignment_start\talignment_end")
def nruns(fa, contig):
    pos = 0; on = False; runs = []
    for l in gzip.open(T + fa, "rt"):
        if l[0] == ">":
            if on: break
            on = l[1:].split()[0].endswith(contig); continue
        if not on: continue
        for m in re.finditer(r"[Nn]+", l):
            s, e = pos + m.start(), pos + m.end()
            if runs and runs[-1][1] == s: runs[-1][1] = e
            else: runs.append([s, e])
        pos += len(l.rstrip("\n"))
    return pos, runs
aln = collections.defaultdict(lambda: [10**12, 0])
for l in gzip.open(A, "rt"):
    f = l.split("\t")
    if f[0].endswith("JBKABS010000018.1"): a = aln[f[5]]; a[0] = min(a[0], int(f[2])); a[1] = max(a[1], int(f[3]))
for fa, contig, tel in (("NA18982_hap1_hprc_r2_v1.0.1.fa.gz", "JBKABS010000018.1", "NA18982_hap1_hprc_r2_v1.0.1"), ("HG03521_hap2_hprc_r2_v1.0.1.fa.gz", "CM094434.1", "HG03521_hap2_hprc_r2_v1.0.1"), ("HG02922_hap1_hprc_r2_v1.0.1.fa.gz", "JBHDVO010000052.1", "HG02922_hap1_hprc_r2_v1.0.1")):
    n, runs = nruns(fa, contig)
    tl = [l.split("\t") for l in open(T + "telomeres/" + tel + ".telo.tsv") if l.split("\t")[0].endswith(contig)]
    end = max(int(x[2]) - int(x[1]) for x in tl if int(x[1]) > 0)
    for s, e in runs:
        if contig == "JBKABS010000018.1":
            for ch, (a0, a1) in sorted(aln.items()): print(f"{contig}\t{n}\t{end}\t{s}\t{e}\t{ch}\t{a0}\t{a1}")
        else: print(f"{contig}\t{n}\t{end}\t{s}\t{e}\t.\t.\t.")
PY
add chimera_contigs.tsv "octopus01:/moosefs/pangenomes/HPRCv2/{NA18982_hap1,HG03521_hap2,HG02922_hap1}_hprc_r2_v1.0.1.fa.gz + telomeres/*.telo.tsv + $M/../aln-ba8599f934840b4b1a836e83fee938d9c0bc5e77/NA18982_hap1_hprc_r2_v1.0.1-vs-chm13v2.0_maskedY_rCRS.fa.PanSN.p95.Pinf.aln.paf.gz" "$(md5 /moosefs/guarracino/HPRCv2/aln-ba8599f934840b4b1a836e83fee938d9c0bc5e77/NA18982_hap1_hprc_r2_v1.0.1-vs-chm13v2.0_maskedY_rCRS.fa.PanSN.p95.Pinf.aln.paf.gz)" "python on the cluster: N runs of the three contigs (positions only), length of the terminal telomere, extent of the NA18982 hap1 contig alignments to each CHM13 chromosome"
echo "done"
