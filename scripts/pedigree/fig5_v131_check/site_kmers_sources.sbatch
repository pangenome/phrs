#!/bin/bash
#SBATCH -J sitekm -c 8 --mem=16G -t 12:00:00 --exclude=octopus07
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/site_kmers_sources.%j.log
# Error k-mers of the PAN028#2 chr18 site fix for the Element (cell line) and Illumina blood reads (their meryl databases were deleted),
# to update tables/qv_by_read_source.tsv exactly. Same windows as edit_kmers.py (20 bp on each side of the edit, every 21-mer touching a
# changed base; old = before, new = after). Every read of the source is scanned: reads holding any of the k-mers or their reverse
# complements (grep -F) are kept, then each k-mer is looked up (both strands) in the kept reads. missing = k-mer positions absent from reads.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; H="PAN028#2"; O=v132_work/round5/kmers; log(){ echo "[$(date -Is)] $*"; }
SRA=/gnu/store/sjzg68akxlirqmm9vmmhrfvxnvdx7fa7-sra-tools-2.10.6/bin; W=$(mktemp -d /scratch/$USER/tmp/phrs/sitekm.XXXX); trap 'rc=$?; rm -rf $W; echo "exit status $rc"' EXIT
log "start on $(hostname), work $W"
python3 - $H v132_work/round5/$H.site.vcf.gz v132_work/reasm_applied/$H.fa $W <<'PY'
import sys, gzip, subprocess
H, V, FA, W = sys.argv[1:5]; F = 20; k = 21
E = [l.split("\t") for l in gzip.open(V, "rt") if l[0] != "#"]; assert len(E) == 1, len(E); c, p, r, a = E[0][0], int(E[0][1]) - 1, E[0][3].upper(), E[0][4].upper()
s = "".join(subprocess.run(["/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools", "faidx", FA, f"{c}:{p - F + 1}-{p + len(r) + F}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:]).upper()
assert s[F:F + len(r)] == r, "REF mismatch"; old = s; new = s[:F] + a + s[F + len(r):]
rc = lambda x: x[::-1].translate(str.maketrans("ACGT", "TGCA"))
with open(f"{W}/win.tsv", "w") as f: f.write(f"old\t{old}\nnew\t{new}\n")
km = {x[i:i + k] for x in (old, new) for i in range(len(x) - k + 1)}
with open(f"{W}/pats.txt", "w") as f: f.write("".join(f"{x}\n{rc(x)}\n" for x in sorted(km)))
print(f"{c}:{p + 1} {r}>{a}: windows {len(old)} and {len(new)} bp, {len(km)} distinct 21-mers", file=sys.stderr)
PY
E=$(awk -F'\t' '$2 == "PAN028" && $3 == "element_cell" {print $1}' scripts_tmp/short_runs_all.tsv); B=$(awk -F'\t' '$2 == "PAN028" && $3 == "illumina_blood" {print $1}' scripts_tmp/short_runs_all.tsv)
log "element run $E files $(ls short/element/$E/*.fastq.gz | tr '\n' ' '), blood run $B"
scan(){  # $1 label, then the command that writes the FASTQ to stdout; one pass: lines counted and site reads kept, every exit status checked
  local L=$1; shift; set +e; "$@" 2> $W/$L.err | tee >(wc -l > $W/$L.lines) | awk 'NR % 4 == 2' | grep -F -f $W/pats.txt > $W/$L.hits; local s=("${PIPESTATUS[@]}"); set -e
  [ ${s[0]} = 0 ] && [ ${s[1]} = 0 ] && [ ${s[2]} = 0 ] && [ ${s[3]} -le 1 ] || { echo "ERROR $L exit status ${s[*]}: $(tail -3 $W/$L.err)"; return 1; }
  sleep 5; log "$L: $(cat $W/$L.lines) FASTQ lines, $(wc -l < $W/$L.hits) reads with a site k-mer"; }
P=(); for f in short/element/$E/*.fastq.gz; do scan el.$(basename $f .fastq.gz) zcat $f & P+=($!); done
scan bl $SRA/fastq-dump --split-spot -Z short/sra/$B.sra & P+=($!)
for p in ${P[*]}; do wait $p; done; log "all reads scanned"
cat $W/el.*.hits > $W/element.hits
python3 - $W > $O/$H.sources.tsv <<'PY'
import sys
W = sys.argv[1]; k = 21; rc = lambda x: x[::-1].translate(str.maketrans("ACGT", "TGCA"))
win = dict(l.rstrip("\n").split("\t") for l in open(f"{W}/win.tsv"))
print("source\tmissing_old\tmissing_new\tdelta")
for lab, fn in (("element_cell", "element.hits"), ("illumina_blood", "bl.hits")):
    reads = [l.strip() for l in open(f"{W}/{fn}")]
    have = lambda x: any(x in r or rc(x) in r for r in reads)
    m = {t: sum(not have(w[i:i + k]) for i in range(len(w) - k + 1)) for t, w in win.items()}
    print(f"{lab}\t{m['old']}\t{m['new']}\t{m['new'] - m['old']}")
PY
cat $O/$H.sources.tsv; log "DONE"
