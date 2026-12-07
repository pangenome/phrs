#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J patch1pkg
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/patch1pkg.%j.log
# v1.3.1-patch1 package (user 2026-12-02/04): corrected assemblies of g1_finals_patch1.tsv and their tables, in $D/release_v1.3.1-patch1 (new).
# assemblies/: hard links to the finals (FASTA, .fai, .gzi; no copy); manifest.tsv (bytes, contigs, bp, md5); original_contig_lengths.tsv (norm_v131).
# tables/: per person v131p1.<SM>.{changes,summary}.tsv (g1_changes_report.py, merqury tag of the finals list, column 4), .family_sites.tsv and .family_summary.tsv
#   (family_sites.py), .reverts.tsv (revert_list.py: single differences put back to the released allele).
# corrections/: corrections.{tsv,bed} (error_nature.py .nature.tsv/.errors.bed, all changes), corrections.subtelomeres.{tsv,bed}
#   (changes with release interval within 500 kb of a contig end).
set -euxo pipefail
trap 'echo "exit status $? at line ${LINENO}"' EXIT
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; T=$D/scripts_tmp; cd $D; O=$D/release_v1.3.1-patch1; FT=$T/g1_finals_patch1.tsv; SUB=500000
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; MM=$T/minimap2-2.31/minimap2
log () { echo "[$(date -Is)] $*"; }
[ -e $O ] && { echo "ERROR $O exists"; exit 1; }
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/patch1pkg.XXXX); export TMPDIR=$W
trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT
mkdir -p $O/assemblies $O/tables $O/corrections; log "start on $(hostname): finals $FT, out $O"; cat $FT
printf "version\tsample\thaplotype\tpath\tbytes\tcontigs\tbp\tmd5\n" > $O/manifest.tsv; printf "version\tsample\thaplotype\tcontig\tlength\n" > $O/original_contig_lengths.tsv
tail -n +2 $FT | while IFS=$'\t' read -r v sm dir MQ; do
  R=$dir/..; for f in changes summary raised; do [ -s $R/report.$MQ.$f.tsv ] || { echo "ERROR missing $R/report.$MQ.$f.tsv"; exit 1; }; done
  [ $(wc -l < $R/report.$MQ.raised.tsv) -eq 1 ] || { echo "ERROR $sm has changes that raise error k-mers"; exit 1; }
  cp $R/report.$MQ.changes.tsv $O/tables/v131p1.$sm.changes.tsv; cp $R/report.$MQ.summary.tsv $O/tables/v131p1.$sm.summary.tsv
  cp $R/report.$MQ.family.sites.tsv $O/tables/v131p1.$sm.family_sites.tsv; cp $R/report.$MQ.family.summary.tsv $O/tables/v131p1.$sm.family_summary.tsv
  cp $R/reverts.tsv $O/tables/v131p1.$sm.reverts.tsv
  for h in 1 2; do f=$dir/$sm#$h.fa.gz; for x in "" .fai .gzi; do ln $f$x $O/assemblies/; done
    printf "v1.3.1-patch1\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $sm $h assemblies/$sm#$h.fa.gz $(stat -c %s $f) $(wc -l < $f.fai) $(awk '{s += $2} END {printf "%.0f", s}' $f.fai) $(md5sum < $f | cut -c1-32) >> $O/manifest.tsv
    awk -F'\t' -v s=$sm -v h=$h '{print "v131\t" s "\t" h "\t" $1 "\t" $2}' norm_v131/$sm#$h.fa.gz.fai >> $O/original_contig_lengths.tsv
    log "$sm h$h: linked, md5 done"; done
done
log "error_nature.py"; $MM --version
python3 $T/error_nature.py $S $MM $D $O/tables $O/corrections/all $FT
mv $O/corrections/all.nature.tsv $O/corrections/corrections.tsv; mv $O/corrections/all.errors.bed $O/corrections/corrections.bed
python3 - $O <<'PY'
import csv, sys
O = sys.argv[1]; L = {r["contig"]: int(r["length"]) for r in csv.DictReader(open(f"{O}/original_contig_lengths.tsv"), delimiter="\t")}
rows = list(csv.DictReader(open(f"{O}/corrections/corrections.tsv"), delimiter="\t")); k = list(rows[0].keys())
sub = [r for r in rows if int(r["orig_start"]) < 500000 or int(r["orig_end"]) > L[r["contig"]] - 500000]
with open(f"{O}/corrections/corrections.subtelomeres.tsv", "w") as o:
    o.write("\t".join(k) + "\n"); o.writelines("\t".join(r[x] for x in k) + "\n" for r in sub)
ids = {(r["contig"], r["change_id"]) for r in sub}; n = 0
with open(f"{O}/corrections/corrections.subtelomeres.bed", "w") as o:
    for l in open(f"{O}/corrections/corrections.bed"):
        f = l.split("\t")
        if (f[0], f[3].split("|")[0]) in ids: o.write(l); n += 1
if n != len(sub): sys.exit(f"ERROR subtelomeres: {len(sub)} changes, {n} BED lines")
print(f"subtelomeres (within 500 kb of a contig end): {len(sub)} of {len(rows)} changes", file=sys.stderr)
PY
log "files: $(find $O -type f | wc -l)"; cat $O/manifest.tsv; log "DONE"
