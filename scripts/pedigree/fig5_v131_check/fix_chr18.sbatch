#!/bin/bash
#SBATCH -J fixchr18 -c 4 --mem=64G -t 6:00:00 --exclude=octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/fix_chr18.%j.log
# v1.3.2 site fix (user 2026-12-16 "solo chr18"): PAN028#2 chr18 run of 5 T at 64,200,262 -> 4 T (fix_site.py) into v132_work/round5
# (the 7 other haplotypes linked from round4), then the release VCF and chain of PAN028#2 (release_v132_vcf.py) and the change list
# (v132_ledger.py) with FINAL_DIR=v132_work/round5. Regression first: both scripts with FINAL_DIR=round4 must give the current release
# files (VCF records and chain of PAN028#2, changes tables of all 8 haplotypes) byte for byte. SKIP_FIX=1 reuses v132_work/round5.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; P=release_v1.3.2; Y=scripts_tmp; H="PAN028#2"
B=/gnu/store/2vhd0r98x47gy8fcn4dnq7vq9ybnmm4w-bcftools-1.21/bin/bcftools; log(){ echo "[$(date -Is)] $*"; }
W=$(mktemp -d /tmp/fixchr18.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT; log "start on $(hostname), work $W"
FINAL_DIR=v132_work/round4 python3 $Y/release_v132_vcf.py $H $W/reg_vcf
cmp <($B view -H $W/reg_vcf/$H.v1.3.1_to_v1.3.2.vcf.gz) <($B view -H $P/vcf/PAN028.hap2.v1.3.1_to_v1.3.2.vcf.gz); cmp $W/reg_vcf/$H.v1.3.1_to_v1.3.2.chain $P/chain/PAN028.hap2.v1.3.1_to_v1.3.2.chain
log "regression: release VCF records and chain of $H identical to the release"
FINAL_DIR=v132_work/round4 python3 $Y/v132_ledger.py $W/reg_ledger
for f in tsv structural.tsv; do cmp $W/reg_ledger.$f $P/changes/changes.$f; done; cmp <(sort $W/reg_ledger.summary.tsv) <(sort $P/changes/changes.summary.tsv)
log "regression: changes tables identical to the release (summary: same rows, order by the new label)"
if [ -n "${SKIP_FIX:-}" ]; then log "SKIP_FIX: v132_work/round5 from an earlier run"; ls -la v132_work/round5/$H.*; else
[ -e v132_work/round5 ] && { echo "ERROR v132_work/round5 exists"; exit 1; }
python3 $Y/fix_site.py $H chr18 64200262 5 v132_work/round5
for h in PAN010#1 PAN010#2 PAN011#1 PAN011#2 PAN027#1 PAN027#2 PAN028#1; do for x in fa fa.fai final.vcf.gz final.vcf.gz.tbi; do ln -s $D/v132_work/round4/$h.$x v132_work/round5/$h.$x; done; done; fi
FINAL_DIR=v132_work/round5 python3 $Y/release_v132_vcf.py $H v132_work/release_vcf_r5
mkdir -p v132_work/ledger_r5; FINAL_DIR=v132_work/round5 python3 $Y/v132_ledger.py v132_work/ledger_r5/v132
log "VCF records: release $($B view -H $P/vcf/PAN028.hap2.v1.3.1_to_v1.3.2.vcf.gz | wc -l), new $($B view -H v132_work/release_vcf_r5/$H.v1.3.1_to_v1.3.2.vcf.gz | wc -l)"
diff <($B view -H $P/vcf/PAN028.hap2.v1.3.1_to_v1.3.2.vcf.gz | cut -f1,2,8 ) <($B view -H v132_work/release_vcf_r5/$H.v1.3.1_to_v1.3.2.vcf.gz | cut -f1,2,8) > $W/vcfdiff.txt || [ $? = 1 ]
log "VCF records with a different position or SRC: $(grep -c '^[<>]' $W/vcfdiff.txt)"; cat $W/vcfdiff.txt
log "changes: release $(($(wc -l < $P/changes/changes.tsv) - 1)), new $(($(wc -l < v132_work/ledger_r5/v132.tsv) - 1))"
diff $P/changes/changes.tsv v132_work/ledger_r5/v132.tsv > $W/chdiff.txt || [ $? = 1 ]; log "changes rows differing: $(grep -c '^[<>]' $W/chdiff.txt), on haplotypes: $(grep '^[<>]' $W/chdiff.txt | cut -f1 | sed 's/^[<>] //' | sort | uniq -c | tr '\n' ' ')"
grep '^[<>]' $W/chdiff.txt | awk -F'\t' '$2 != "PAN028#2#chr18"' | head -3
log "DONE"
