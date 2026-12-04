#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 2:00:00
#SBATCH --exclude=octopus05,octopus06,octopus07,octopus11
#SBATCH -J chseq
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/logs/chseq.%j.log
# For every change in nature/<version>.nature.tsv: the released sequence [orig_start, orig_end) (norm_<v>) and the corrected sequence
# [final_start, final_end) (manifest.tsv path), 0-based end excluded. usage: sbatch change_seqs.sbatch NATURE_TSV MANIFEST_TSV OUT_FA
# out FASTA names: <version>|<change_id>|<contig>|rel and |cor (empty sequence allowed). Log: counts per version.
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131; S=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools
python3 - "$1" "$2" "$3" "$D" "$S" <<'PY'
import subprocess, sys
nat, man, out, D, S = sys.argv[1:6]
fin = {(r[0], r[1], r[2]): r[3] for r in (l.rstrip("\n").split("\t") for l in open(man)) if r[0] != "version"}
def get(fa, c, a, b):
    if b <= a: return ""
    return "".join(subprocess.run([S, "faidx", fa, f"{c}:{a + 1}-{b}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:])
n = 0
with open(out, "w") as o:
    for l in open(nat):
        f = l.rstrip("\n").split("\t")
        if f[0] == "version": h = f; continue
        r = dict(zip(h, f)); sm, hp, c = r["sample"], r["haplotype"], r["contig"]
        rel = get(f"{D}/norm_{r['version']}/{sm}#{hp}.fa.gz", c, int(r["orig_start"]), int(r["orig_end"]))
        cor = get(fin[(r["version"], sm, hp)], c, int(r["final_start"]), int(r["final_end"]))
        if len(rel) != int(r["orig_bp"]) or len(cor) != int(r["final_bp"]): sys.exit(f"ERROR length mismatch {r['change_id']} {c}: {len(rel)} vs {r['orig_bp']}, {len(cor)} vs {r['final_bp']}")
        k = f"{r['version']}|{r['change_id']}|{c}"; o.write(f">{k}|rel\n{rel}\n>{k}|cor\n{cor}\n"); n += 1
print(f"{n} changes written to {out}", file=sys.stderr)
PY
