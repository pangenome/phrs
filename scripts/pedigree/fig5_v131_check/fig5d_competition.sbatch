#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH --exclude=octopus05,octopus06,octopus11
# Fig. 5d candidate competition on the final corrected v1.1 assemblies (g1_finals.tsv).
# usage: sbatch fig5d_competition.sbatch OUT_DIR [FINALS_TSV VERSION RELEASED_DIR TRACT_START TRACT_END]
#   (run from the washu_v131 dir; OUT_DIR new, on moosefs; work on node scratch). Defaults: scripts_tmp/g1_finals.tsv v11 norm_v11
#   136168000 136188000. The tract is given on PAN027#2#chr9 of RELEASED_DIR and taken at the same distance from its end.
# Candidates: the terminal 200 kb of each end (q arms as assembled; p arms reverse-complemented so that the telomere is last):
#   SELFp_chr9q (PAN027#2#chr9, the daughter's paternal chr9q), DAD_chr9h2_CORR (final), DAD_chr9h2_ORIG (released norm_v11),
#   DAD_chr9h1, DAD_chr3h2, DAD_chr19h2 (q), DAD_chr1h1, DAD_chr2p_CONTROL (h1, p): the names of the 2026-11-18 run
#   (paper_prep/figures/fig5_concerted/candidate_similarity_9q.tsv), whose candidate FASTA is not on disk.
# ALL_ENDS=1 in the environment adds every other end of PAN011 (both haplotypes, p and q, DAD_chrNhH_p/q). PAIRS=1 aligns SELFp_chr9q with one
#   candidate at a time with FastGA and ALNtoPAF, the two programs that sweepga runs (sweepga stops in ALNtoPAF on all ends together and on 6q of haplotype 1); only alignments of SELFp_chr9q enter the similarity in either case.
# Steps: sweepga all-vs-all (many:many, no scaffold jumps, FastGA frequency 5000 so that no candidate is filtered out);
#   impg similarity --gfa-engine poa on 2 kb windows of SELFp_chr9q (as fig5_similarity_s.sbatch); per window and candidate the
#   best dice.similarity and its estimated.identity (block identity in poa mode); means inside and outside the tract.
# Tract: PAN027#2#chr9:136,168,000-136,188,000 of the released v1.1 (response/notes/M2_pedigree_completions.md), taken at the same
#   distance from the chromosome end (the last 200 kb of SELF.p chr9 are identical in the released and corrected v1.1).
# out: OUT_DIR/candidates.fa.fai, cand.paf.gz, similarity.tsv.gz (raw impg), per_window.tsv, candidate_graph_dice_9q.tsv
set -euxo pipefail
OUT=$(realpath -m $1); [ -e $OUT ] && { echo "ERROR $OUT exists"; exit 1; }
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; T=$D/scripts_tmp
FT=${2:-$T/g1_finals.tsv}; V=${3:-v11}; REL=${4:-norm_v11}; TS=${5:-136168000}; TE=${6:-136188000}
S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools; BGZ=$(ls -d /gnu/store/*htslib-1.19*/bin/bgzip | head -1)
SWEEPGA=/home/erikg/.cargo/bin/sweepga; IMPG=/home/erikg/.cargo/bin/impg; export PATH=/home/erikg/.cargo/bin:$PATH
mkdir -p /scratch/$USER/tmp/phrs; W=$(mktemp -d /scratch/$USER/tmp/phrs/f5d.XXXX)
trap 'rc=$?; rm -rf $W; echo "exit status $rc at line ${LINENO}"' EXIT; trap 'exit 143' TERM
log () { echo "[$(date -Is)] $*"; }
fin () { awk -F'\t' -v s=$1 -v v=$V '$1 == v && $2 == s {print $3}' $FT; }
SELF=$(fin PAN027); DAD=$(fin PAN011); [ -n "$SELF" ] && [ -n "$DAD" ] || { echo "ERROR no $V rows for PAN027/PAN011 in $FT"; exit 1; }
log "host $(hostname); finals $FT version $V; SELF $SELF; DAD $DAD; released $REL; tract $TS-$TE; work $W; $($SWEEPGA --version); $($IMPG --version)"
E=200000
end () {  # FASTA CONTIG NAME p|q -> the 200 kb end as a FASTA record named NAME
  local L; L=$(awk -v c="$2" '$1 == c {print $2}' "$1.fai")
  if [ $4 = q ]; then $S faidx "$1" "$2:$((L - E + 1))-$L"; else $S faidx -i "$1" "$2:1-$E"; fi | sed "1s/.*/>$3/"
  log "$3: $2 ($4 end) of $1, contig length $L" >&2
}
{ end $SELF/PAN027#2.fa.gz 'PAN027#2#chr9' SELFp_chr9q q
  end $DAD/PAN011#2.fa.gz 'PAN011#2#chr9' DAD_chr9h2_CORR q
  end $REL/PAN011#2.fa.gz 'PAN011#2#chr9' DAD_chr9h2_ORIG q
  end $DAD/PAN011#1.fa.gz 'PAN011#1#chr9' DAD_chr9h1 q
  end $DAD/PAN011#2.fa.gz 'PAN011#2#chr3' DAD_chr3h2 q
  end $DAD/PAN011#2.fa.gz 'PAN011#2#chr19' DAD_chr19h2 q
  end $DAD/PAN011#1.fa.gz 'PAN011#1#chr1' DAD_chr1h1 p
  end $DAD/PAN011#1.fa.gz 'PAN011#1#chr2' DAD_chr2p_CONTROL p; } > $W/candidates.fa
N=8
if [ "${ALL_ENDS:-0}" = 1 ]; then
  for h in 1 2; do for c in $(cut -f1 "$DAD/PAN011#$h.fa.gz.fai" | grep -E '#chr([0-9]+|X|Y)$'); do for a in p q; do
    n=DAD_${c##*#}h${h}
    case "$n $a" in "DAD_chr9h2 q"|"DAD_chr9h1 q"|"DAD_chr3h2 q"|"DAD_chr19h2 q"|"DAD_chr1h1 p"|"DAD_chr2h1 p") continue;; esac
    end "$DAD/PAN011#$h.fa.gz" "$c" ${n}_$a $a >> $W/candidates.fa; N=$((N + 1))
  done; done; done
fi
$S faidx $W/candidates.fa; cat $W/candidates.fa.fai
[ $(wc -l < $W/candidates.fa.fai) -eq $N ] && [ $(awk -v e=$E '$2 != e' $W/candidates.fa.fai | wc -l) -eq 0 ] || { echo "ERROR not $N candidates of $E bp"; exit 1; }
LS=$(awk '$1 == "PAN027#2#chr9" {print $2}' $REL/PAN027#2.fa.gz.fai); TA=$((TS - (LS - E))); TB=$((TE - (LS - E)))
[ $TA -ge 0 ] && [ $TB -le $E ] || { echo "ERROR tract $TA-$TB outside the segment"; exit 1; }
log "released SELF.p chr9 length $LS; tract on SELFp_chr9q: $TA-$TB"
cd $W
if [ "${PAIRS:-0}" = 1 ]; then
  log "FastGA and ALNtoPAF, SELFp_chr9q with one candidate at a time"
  for n in $(cut -f1 candidates.fa.fai | grep -v '^SELFp_chr9q$'); do
    mkdir pair; $S faidx candidates.fa SELFp_chr9q $n > pair/x.fa; (cd pair; FastGA -1:x -T8 -f5000 x.fa x.fa > x.log 2>&1 && ALNtoPAF -x -T8 x.1aln > x.paf 2>> x.log) || { echo "ERROR FastGA or ALNtoPAF on $n"; cat pair/x.log; exit 1; }
    awk -F'\t' '$1 != $6' pair/x.paf >> cand.paf; log "pair $n: $(wc -l < pair/x.paf) alignments"; rm -r pair
  done
else
  log "sweepga all-vs-all"; $SWEEPGA --fastga --fastga-frequency 5000 --num-mappings many:many --scaffold-jump 0 --temp-dir $W --output-file cand.paf candidates.fa
fi
log "PAF lines $(wc -l < cand.paf)"; $BGZ -c cand.paf > cand.paf.gz
awk -v e=$E 'BEGIN {OFS = "\t"; for (a = 0; a < e; a += 2000) print "SELFp_chr9q", a, a + 2000}' > win.bed
log "impg similarity poa, windows $(wc -l < win.bed)"
$IMPG similarity --alignment-files cand.paf.gz --target-bed win.bed --sequence-files candidates.fa --gfa-engine poa --no-merge \
  --num-mappings many:many --scaffold-jump 0 --threads $SLURM_CPUS_PER_TASK > sim.tsv
log "similarity lines $(wc -l < sim.tsv)"; head -1 sim.tsv
python3 - sim.tsv $TA $TB <<'PY'
import csv, sys, collections
f, ta, tb = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
best = {}  # (window start, candidate) -> (dice, identity): the best SELFp_chr9q-vs-candidate pair in the window
for r in csv.DictReader(open(f), delimiter="\t"):
    a, b = r["group.a"].split(":")[0], r["group.b"].split(":")[0]
    if a != "SELFp_chr9q" or b == "SELFp_chr9q": continue
    k = (int(r["start"]), b); v = (float(r["dice.similarity"]), float(r["estimated.identity"]))
    if k not in best or v > best[k]: best[k] = v
with open("per_window.tsv", "w") as o:
    o.write("window_start\tcandidate\tin_tract\tdice\tblock_identity\n")
    for (w, c), (d, i) in sorted(best.items()): o.write(f"{w}\t{c}\t{int(ta <= w < tb)}\t{d}\t{i}\n")
nwin = collections.Counter((c, ta <= w < tb) for (w, c) in best)
with open("candidate_graph_dice_9q.tsv", "w") as o:
    o.write("candidate\ttract_dice\ttract_block_identity\ttract_windows\toutside_dice\toutside_block_identity\toutside_windows\n")
    for c in sorted({c for (_, c) in best}):
        row = [c]
        for t in (True, False):
            v = [best[(w, cc)] for (w, cc) in best if cc == c and (ta <= w < tb) == t]
            row += [f"{sum(x[0] for x in v) / len(v):.4f}", f"{sum(x[1] for x in v) / len(v):.4f}", str(len(v))] if v else ["NA", "NA", "0"]
        o.write("\t".join(row) + "\n")
print(open("candidate_graph_dice_9q.tsv").read(), file=sys.stderr)
PY
mkdir -p $OUT; cp candidates.fa.fai cand.paf.gz per_window.tsv candidate_graph_dice_9q.tsv $OUT/; gzip -c sim.tsv > $OUT/similarity.tsv.gz
log "DONE $OUT"
