#!/bin/bash
#SBATCH -J kmer_ref5m
#SBATCH -p allnodes
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 03:00:00
#SBATCH -o /moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer/logs/%x.%j.log
# 5 Mb reference for the kmer5m call: the same 960 reference flanks as the 500 kb run (k500/ref.names), as 5 Mb flanks, cut into 5 kb windows
# (kmer_windows.py), mash sketch k 21 s 1000. Check: windows 0-99 of each reference equal the 500 kb reference windows (sequence md5).
# usage: sbatch kmer_ref5m.sbatch      out: kmer/k5m_ref/ref.names ref.msh ref.nwin
set -euxo pipefail
D=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/kmer; S=$D/scripts; O=$D/k5m_ref; mkdir -p $O
F5=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/hprcv2.telo_5Mb_trimmed.clean28.fa.gz; F=/moosefs/guarracino/HPRCv2/PHR_III/hprcv2.1Mb.telo_500kb_trimmed.fa.gz
MAP=/moosefs/guarracino/HPRCv2/PHR_III/flank5mb/hprcv2.telo_5Mb_trimmed.all.names.tsv
export PATH=/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin:/gnu/store/zpvpvr4lmqlsb07lcapwjjh4ybp1cba6-mash-2.1/bin:$PATH
PY=/gnu/store/0lgafk053frwnlxa6fqdd0xk357mh6gd-python-3.11.14/bin/python3
W0=/scratch/$USER/tmp/phrs/kmer_ref5m.$SLURM_JOB_ID; mkdir -p $W0; trap 'rm -rf $W0' EXIT
date; hostname
awk -F'\t' 'NR == FNR {r[$1]; next} ($2 in r) {print $1}' $D/k500/ref.names $MAP > $O/ref.names
echo "500 kb references $(wc -l < $D/k500/ref.names), mapped to 5 Mb flanks $(wc -l < $O/ref.names)"
[ $(wc -l < $O/ref.names) -eq $(wc -l < $D/k500/ref.names) ] || { echo "ERROR not every reference has a 5 Mb flank"; exit 1; }
grep -vxFf <(cut -f1 $F5.fai) $O/ref.names && { echo "ERROR references missing from $F5"; exit 1; }
$PY $S/kmer_windows.py $F5 $O/ref.names 5000 $W0/ref.fa
$PY $S/kmer_windows.py $F $D/k500/ref.names 5000 $W0/ref500.fa
$PY - $W0/ref.fa $W0/ref500.fa $MAP <<'E'
import sys, hashlib
to5 = dict(l.rstrip("\n").split("\t")[::-1] for l in open(sys.argv[3]))
def read(f, conv=None, maxi=None):
    d = {}; nm = None
    for l in open(f):
        if l[0] == ">":
            fl, i, s = l[1:].strip().split("|"); nm = (conv[fl] if conv else fl, int(i)) if maxi is None or int(i) < maxi else None
        elif nm: d[nm] = hashlib.md5(l.strip().encode()).hexdigest()
    return d
a = read(sys.argv[1], maxi=100); b = read(sys.argv[2], conv=to5)
diff = [k for k in b if a.get(k) != b[k]]
print(f"windows 0-99: 5 Mb {len(a)}, 500 kb {len(b)}, different or missing {len(diff)} {diff[:3]}")
sys.exit(1 if diff or len(a) != len(b) else 0)
E
mash sketch -k 21 -s 1000 -i -p 8 -o $O/ref $W0/ref.fa
grep -c '>' $W0/ref.fa > $O/ref.nwin; cat $O/ref.nwin; ls -la $O; date
