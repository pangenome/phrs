#!/usr/bin/env python3
"""Derived compact tables for the audit group `pedigree` (scripts/ci/audit_groups/pedigree.py).

usage (repo root, ssh access to octopus01, samtools and minimap2 on this computer): python3 scripts/ci/audit_groups/make_pedigree_sources.py
The cluster is only read, through ssh to stdout: nothing is written there. Sequence is read in memory and not stored.
Writes in data/audit_sources/pedigree/:
  derived_9q_checks.tsv    the 21-mer check of the released PAN011 chr9q haplotype 2 end against the chr1p end of haplotype 1, and the
                           minimap2 asm5 alignment of the 20 kb tract of PAN027 to the last 3 Mb of PAN011 chr9 haplotype 1 (v1.3.2)
  v132_scan_log_heads.log  first lines of the three logs of the PAN011 to PAN027, PAN010 to PAN027 and PAN027 to PAN028 similarity runs (tool versions, FastGA frequency, groups, sweepga call)
  margin_axis_cut.tsv      windows below the margin axis cut of Response Figure 2 and the margin quantiles (linear interpolation, 6 decimals), per transmission, from the class winners of the final scan
and appends their rows to MANIFEST.tsv."""
import csv, gzip, hashlib, io, re, subprocess, sys, time
import numpy as np
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]; OUT = ROOT / "data/audit_sources/pedigree"
W = "/moosefs/guarracino/HPRCv2/PHR_III/pedigrees/washu_v131"; SAM = "/gnu/store/wzsmrd0x9qb0bdydrg479fq7z5p2v3cc-samtools-1.19/bin/samtools"
log = lambda *a: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *a, flush=True)
K, PROBES, LAST_MB, TRACT = 21, (0, 1000, 20000, 60000), 3, "PAN027#2#chr9:136175665-136195664"  # k of Merqury, positions probed by the collinearity check, v1.3.2 tract


def ssh(cmd):  # stdout of a read-only command on octopus01
    log("ssh octopus01", cmd[:200]); return subprocess.run(["ssh", "octopus01", cmd], capture_output=True, check=True).stdout


def fasta(path, region): return "".join(l for l in ssh(f"{SAM} faidx {path} '{region}'").decode().split("\n") if not l.startswith(">")).upper()
def fai_len(path, name): return int(next(l.split("\t")[1] for l in ssh(f"cat {path}.fai").decode().split("\n") if l.split("\t")[0] == name))


comp = str.maketrans("ACGT", "TGCA"); rc = lambda s: s.translate(comp)[::-1]; canon = lambda s: min(s, rc(s))
readme = (ROOT / "scripts/pedigree/fig5_v131_check/README.md").read_text()
blk = int(re.search(r"The last ([\d,]+) bp of PAN011 chr9 haplotype 2", readme).group(1).replace(",", "")); log(f"block of the released end: {blk} bp (fig5_v131_check/README.md)")
rows = []
A131 = f"{W}/assemblies"; c9, c1 = "PAN011.chr9.haplotype2.maternal", "PAN011.chr1.haplotype1.paternal"; L9 = fai_len(f"{A131}/PAN011_hap2.v1.3.1.raw.fa.gz", c9)
end = fasta(f"{A131}/PAN011_hap2.v1.3.1.raw.fa.gz", f"{c9}:{L9 - blk + 1}-{L9}"); p1 = fasta(f"{A131}/PAN011_hap1.v1.3.1.raw.fa.gz", f"{c1}:1-200000")
assert len(end) == blk and len(p1) == 200000, (len(end), len(p1))
pos = {}
for j in range(len(p1) - K + 1):
    if "N" not in p1[j:j + K]: pos.setdefault(canon(p1[j:j + K]), []).append(j)
ks = [i for i in range(blk - K + 1) if "N" not in end[i:i + K]]; inside = sum(canon(end[i:i + K]) in pos for i in ks)
log(f"canonical {K}-mers of the released end: {len(ks)}, in the first 200 kb of PAN011 chr1 haplotype 1: {inside}")
# the reverse-complement copy sits on one anti-diagonal: end position i + chr1 position j = constant
from collections import Counter
anti = Counter(i + j for i in ks for j in pos.get(canon(end[i:i + K]), [])); off, n_off = anti.most_common(1)[0]
log(f"dominant anti-diagonal i + j = {off}: {n_off} {K}-mers")
probe = {p: any(p + j == off for j in pos.get(canon(end[p:p + K]), [])) for p in PROBES}
rows += [("kmer_block_bp", blk, "last bp of PAN011 chr9 haplotype 2, v1.3.1 (fig5_v131_check/README.md)"), ("kmer_k", K, "Merqury k"),
         ("kmer_total", len(ks), "canonical k-mers without N"), ("kmer_in_chr1p", inside, "of them in the first 200 kb of PAN011 chr1 haplotype 1 (both strands)"),
         ("kmer_anti_diagonal_kmers", n_off, f"k-mers on the dominant anti-diagonal i+j={off}")] + [(f"collinear_probe_{p}", int(v), "probe position on the dominant anti-diagonal (1 yes, 0 no)") for p, v in probe.items()]
# minimap2 asm5 of the tract against the last 3 Mb of PAN011 chr9 haplotype 1, corrected assemblies v1.3.2
A132 = f"{W}/release_v1.3.2/assemblies"; L1 = fai_len(f"{A132}/PAN011#1.fa.gz", "PAN011#1#chr9")
tg = ">t\n" + fasta(f"{A132}/PAN011#1.fa.gz", f"PAN011#1#chr9:{L1 - LAST_MB * 10**6 + 1}-{L1}"); qy = ">q\n" + fasta(f"{A132}/PAN027#2.fa.gz", TRACT)
import tempfile
with tempfile.TemporaryDirectory() as t:
    Path(t, "t.fa").write_text(tg + "\n"); Path(t, "q.fa").write_text(qy + "\n")
    MMV = subprocess.run(["minimap2", "--version"], capture_output=True, text=True, check=True).stdout.strip(); log(f"minimap2 version {MMV}")
    for preset in ("asm5", "asm20"):
        paf = subprocess.run(["minimap2", "-c", "-x", preset, f"{t}/t.fa", f"{t}/q.fa"], capture_output=True, text=True, check=True).stdout
        al = [l.split("\t") for l in paf.strip().split("\n") if l]; log(f"minimap2 -x {preset}: {len(al)} alignments")
        rows += [(f"{preset}_alignments", len(al), f"minimap2 {MMV} -x {preset} of {TRACT} (v1.3.2) against the last {LAST_MB} Mb of PAN011#1#chr9"), (f"{preset}_aligned_bp", sum(int(a[10]) for a in al), "sum of alignment block lengths (PAF column 11)"), (f"{preset}_matching_bp", sum(int(a[9]) for a in al), "sum of residue matches (PAF column 10)")]
with open(OUT / "derived_9q_checks.tsv", "w") as f:
    f.write("check\tvalue\tdetail\n"); f.writelines(f"{a}\t{b}\t{c}\n" for a, b, c in rows)
# windows below the margin axis cut of Response Figure 2
cut = float(re.search(r"xlim = tr\(c\((-[\d.]+),", (ROOT / "scripts/pedigree/fig5_v131_check/margins/plot_margins.R").read_text()).group(1)); log(f"axis cut {cut} (plot_margins.R)")
QL = [float(x) for x in re.search(r"quantiles \(([\d., ]+)\)", (ROOT / "scripts/pedigree/fig5_v131_check/wholecmp/margins/margins.log").read_text()).group(1).split(", ")]; log(f"quantile levels {QL} (margins.log, linear interpolation)")
TR = {"pat": "PAN027pat_vs_PAN011_joint", "mat": "PAN027mat_vs_PAN010_joint", "kid": "PAN028mat_vs_PAN027_joint"}; res = []
for t, c in TR.items():
    src = f"{W}/v132/wholecmp/scoring/ani_n10_whole/own/n18/{t}/outputs/{c}.class_winners.impg_similarity.tsv.gz"; raw = ssh(f"cat {src}"); md5 = hashlib.md5(raw).hexdigest(); win = {}
    for r in csv.DictReader(io.TextIOWrapper(gzip.open(io.BytesIO(raw)), newline=""), delimiter="\t"):
        win.setdefault((r["chrom"], r["start"], r["end"]), {})[r["winner_class"]] = float(r["estimated.identity"])
    both = [d["same_chrom"] - d["interchrom"] for d in win.values() if "same_chrom" in d and "interchrom" in d]
    res.append((t, cut, len(win), len(both), sum(m < cut for m in both), src, md5, *np.quantile(both, QL).round(6))); log(f"{t}: windows {len(win)}, with both classes {len(both)}, margin < {cut}: {res[-1][4]} (source md5 {md5})")
with open(OUT / "margin_axis_cut.tsv", "w") as f:
    f.write("transmission\tcut\twindows_scored\twindows_with_both_classes\twindows_below_cut\t" + "\t".join(f"q{x:g}" for x in QL) + "\n"); f.writelines("\t".join(map(str, r[:5] + r[7:])) + "\n" for r in res)
LG = f"{W}/v132/wholecmp/scoring/ani_n10_whole/logs"; names = ("sim_pat.2995755", "sim_mat.2995757", "sim_kid.2995759")
heads = "".join(f"== {n}\n" + ssh(f"head -n 4 {LG}/{n}.log | cut -c1-420; grep -m1 -a 'sweepga --num-mappings' {LG}/{n}.log | cut -c1-300").decode() for n in names); (OUT / "v132_scan_log_heads.log").write_text(heads)
hmd5 = hashlib.md5(heads.encode()).hexdigest(); log(f"v132_scan_log_heads.log md5 {hmd5}")
man = OUT / "MANIFEST.tsv"; have = man.read_text().split("\n"); sq = " ".join(f"octopus01:{x}" for x in (f"{A131}/PAN011_hap2.v1.3.1.raw.fa.gz", f"{A131}/PAN011_hap1.v1.3.1.raw.fa.gz", f"{A132}/PAN011#1.fa.gz", f"{A132}/PAN027#2.fa.gz"))
with open(man, "a") as f:
    for n, o, m, how in [("derived_9q_checks.tsv", sq, "not applicable (derived from four sequence files, see origin)", "scripts/ci/audit_groups/make_pedigree_sources.py (sequence read through ssh, not stored)")] + \
            [("v132_scan_log_heads.log", f"octopus01:{LG}/{names[0]}.log {names[1]}.log {names[2]}.log", f"{hmd5} (md5 of this extract, the logs are 26 MB each)", "first 4 lines and the first sweepga command line of each log, cut to 420 and 300 characters, by scripts/ci/audit_groups/make_pedigree_sources.py (ssh, read only)")] + \
            [("margin_axis_cut.tsv", f"octopus01:{r[5]}", r[6], "scripts/ci/audit_groups/make_pedigree_sources.py (class winners read through ssh, md5 of the stream)") for r in res]:
        if not any(l.startswith(f"{n}\t{o}\t") for l in have): f.write(f"{n}\t{o}\t{m}\t{how}\n"); log(f"MANIFEST row added for {n}")
        else: log(f"MANIFEST row for {n} {o[:60]} already present")
log("done")
