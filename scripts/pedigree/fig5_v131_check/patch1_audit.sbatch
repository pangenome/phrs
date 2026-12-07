#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 6:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J p1audit
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/p1audit.%j.log
# Audit of release_v1.3.1-patch1 before sharing. 1) per haplotype: rebuild patch1 from norm_v131 by replacing every change interval
# [orig_start, orig_end) with the patch1 bases [final_start, final_end) (tables/v131p1.SM.changes.tsv); identical to assemblies/SM#H.fa.gz
# contig by contig, and released == patch1 on the 1 kb before and after every change (else ERROR). 2) bcftools consensus warnings in
# the latest collabvcf log (the md5 of the files at the public URL: url_md5.sbatch, or locally where the CA certificates exist).
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; cd $D; P=$D/release_v1.3.1-patch1; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
log () { echo "[$(date -Is)] $*"; }; log "start on $(hostname)"
python3 - $S $D $P <<'PY'
import csv, subprocess, sys
S, D, P = sys.argv[1:4]; bad = 0
def seqs(fa):
    out, name, buf = {}, None, []
    p = subprocess.Popen(["bash", "-c", f"zcat {fa}"], stdout=subprocess.PIPE, text=True)
    for l in p.stdout:
        if l[0] == ">":
            if name: out[name] = "".join(buf)
            name, buf = l[1:].split()[0], []
        else: buf.append(l.strip())
    out[name] = "".join(buf); p.wait(); return out
for sm in ("PAN010", "PAN011", "PAN027", "PAN028"):
    rows = list(csv.DictReader(open(f"{P}/tables/v131p1.{sm}.changes.tsv"), delimiter="\t"))
    for h in "12":
        R, F = seqs(f"{D}/norm_v131/{sm}#{h}.fa.gz"), seqs(f"{P}/assemblies/{sm}#{h}.fa.gz")
        if list(R) != list(F): print(f"ERROR {sm}#{h} contig names or order differ"); bad += 1
        nch = flank = 0
        for c in R:
            ch = sorted((int(r["orig_start"]), int(r["orig_end"]), int(r["final_start"]), int(r["final_end"]), r["change_id"]) for r in rows if r["contig"] == c and r["haplotype"] == h)
            out, p = [], 0
            for o0, o1, f0, f1, cid in ch:
                if o0 < p: print(f"ERROR overlapping changes {c} {cid}"); bad += 1
                out += [R[c][p:o0], F[c][f0:f1]]; p = o1; nch += 1
                if R[c][max(0, o0 - 1000):o0] != F[c][max(0, f0 - 1000):f0] or R[c][o1:o1 + 1000] != F[c][f1:f1 + 1000]: print(f"ERROR flank differs {c} {cid}"); flank += 1
            out.append(R[c][p:]); rebuilt = "".join(out)
            if rebuilt != F[c]: print(f"ERROR {c}: release + change intervals != patch1 ({len(rebuilt)} vs {len(F[c])} bp)"); bad += 1
        bad += flank
        print(f"{sm}#{h}: {len(R)} contigs, {nch} changes; release outside the change intervals + patch1 inside them == patch1: {'yes' if not bad else 'NO'}; 1 kb flanks differing: {flank}", flush=True)
sys.exit(1 if bad else 0)
PY
L=$(ls -t logs/collabvcf.*.log | head -1); log "consensus warnings in $L:"; grep -v '^+' $L | grep -i -E "warn|skip|overlap|not match" | head || echo "none"
log "DONE"
