#!/bin/bash
#SBATCH -J c21 -c 16 --mem=40G -t 0:20:00 -p tux -x tux05
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132/wholecmp/logs/c21.%j.log
set -euo pipefail
MM=/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2; T=/scratch/guarracino/tmp/phrs/c21.$SLURM_JOB_ID; mkdir -p $T
/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 - $T <<'P'
import sys,importlib.util as u
V="/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131/v132"; g=u.spec_from_file_location("x",V+"/wholecmp/scripts/runs_exact_match.py"); m=u.module_from_spec(g); g.loader.exec_module(m)
Q,qi=m.Q["pat"]; P,pi=m.T["pat"]; T=sys.argv[1]; print("target file",P,"query file",Q)
n=[x for x in qi if m.ch(x)=="chr21"][0]; open(T+"/q.fa","wb").write(f">{n}:2900000-3120000\n".encode()+m.seq(Q,qi,n,2900000,3120000)+b"\n")
for h in pi:
    if h.endswith(("h1_chr21","h2_chr21","h2_chr14")): open(T+"/"+h.split("#")[-1]+".fa","wb").write(b">"+h.encode()+b"\n"+m.seq(P,pi,h)+b"\n")
P
for h in h1_chr21 h2_chr21 h2_chr14; do echo "== $h"; $MM -cx asm5 --eqx --secondary=no -t 16 $T/$h.fa $T/q.fa 2>/dev/null | awk 'BEGIN{OFS="\t"}{for(i=13;i<=NF;i++) if($i~/^NM/) n=$i; print $3+2900000,$4+2900000,$5,$6,$8,$9,$10,$11,$12,n}' | sort -k1,1n; done
rm -r /scratch/guarracino/tmp/phrs/c21.$SLURM_JOB_ID
