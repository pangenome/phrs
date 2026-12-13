#!/usr/bin/env python3
"""Decision per short-read candidate of one haplotype (rule agreed 2026-12-07, Q100 style), from blood_check.py + hifi_check.py outputs.
Candidates: Illumina and Element (cell line) both hom-alt PASS, GQ >= 20 in both, DP >= 20 and < 2x median in both, outside IG/TR/HLA.
  flag_cell_line_only  blood Illumina has the assembly base (gVCF 0/0 block)
  correct_repeat       1-2 bp indel in a homopolymer (>= 4 bases) or dinucleotide repeat (>= 3 units), blood Illumina hom_same
  correct_long         blood Illumina hom_same and long reads hom for the ALT: HiFi blood, or ONT duplex where HiFi blood has < 5 reads
  keep_assembly        long reads (HiFi blood, else ONT) >= 90% assembly base
  undecided_*          the rest (repeat indel not hom in blood Illumina; no long reads; other)
usage: short_rule.py HIFI.tsv ONT.tsv REF.fa SAMTOOLS OUT_PREFIX   (ONT.tsv = hifi_check.py on the ONT CRAM for the HiFi long_low rows)
out: OUT_PREFIX.tsv (candidates + repeat, long_class_used, decision), OUT_PREFIX.summary.tsv; log on stderr.
"""
import collections, csv, subprocess, sys, time
H, N, FA, ST, O = sys.argv[1:6]
def log(m): print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {m}", file=sys.stderr, flush=True)
rows = [r for r in csv.DictReader(open(H), delimiter="\t")]
keep = [r for r in rows if r["DP_ok"] == "1" and int(r["GQ_illumina"]) >= 20 and int(r["GQ_element"]) >= 20]
ont = {(r["contig"], r["pos"]): r["long_class"] for r in csv.DictReader(open(N), delimiter="\t")}
log(f"{len(rows):,} candidates outside the mask, {len(keep):,} pass GQ and DP; ONT classes for {len(ont):,}")
def rep(r):
    d = abs(len(r["ref"]) - len(r["alt"]))
    if len(r["ref"]) == len(r["alt"]) or d > 2: return 0
    p = int(r["pos"]); s = subprocess.run([ST, "faidx", FA, f"{r['contig']}:{p + 1}-{p + 60}"], capture_output=True, text=True, check=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
    hp = len(s) - len(s.lstrip(s[0])); u = s[:2]; k = 0
    while s[2 * k:2 * k + 2] == u: k += 1
    return int(hp >= 4 or (u[0] != u[1] and k >= 3))
out = []
for r in keep:
    rp = rep(r); b = r["blood_class"]; lc = r["long_class"]
    if lc == "long_low":
        k = (r["contig"], r["pos"])
        if k not in ont: log(f"ERROR no ONT class for {k}"); sys.exit(1)
        lc = "ont:" + ont[k]
    if b == "ref_block": d = "flag_cell_line_only"
    elif b == "hom_same" and rp: d = "correct_repeat"
    elif b == "hom_same" and lc.endswith("long_hom"): d = "correct_long"
    elif lc.endswith("long_ref"): d = "keep_assembly"
    elif rp: d = "undecided_repeat_blood_not_hom"
    elif lc.endswith("long_low"): d = "undecided_no_long_reads"
    else: d = "undecided_other"
    out.append((r, rp, lc, d))
with open(f"{O}.tsv", "w") as f:
    f.write("\t".join(list(rows[0].keys()) + ["repeat", "long_class_used", "decision"]) + "\n")
    for r, rp, lc, d in out: f.write("\t".join(list(r.values()) + [str(rp), lc, d]) + "\n")
c = collections.Counter(d for *_, d in out)
with open(f"{O}.summary.tsv", "w") as f:
    f.write("decision\tcandidates\n")
    for k, v in sorted(c.items(), key=lambda x: -x[1]): f.write(f"{k}\t{v}\n"); log(f"{k}: {v:,}")
log(f"wrote {O}.tsv, {O}.summary.tsv")
