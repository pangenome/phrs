#!/usr/bin/env python3
"""Count v1.3.1 -> v1.3.2 release VCF records (any kind, SNV or indel) that overlap each pedigree run interval on v1.3.1
coordinates (region_v131 of data/audit_sources/pedigree/runs_read_span.tsv). Reads only CHROM, POS and END (no alleles).
usage: python3 scripts/ci/pedigree_runs_vcf.py > data/audit_sources/pedigree/pedigree_runs_vcf.tsv"""
import csv, subprocess, sys, time
from pathlib import Path
R = Path(__file__).resolve().parents[2]; V = R / "data/pedigree_v1.3.2"
log = lambda m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), m, file=sys.stderr)
iv = sorted({(r["run_id"], r["role"], r["region_v131"]) for r in csv.DictReader(open(R / "data/audit_sources/pedigree/runs_read_span.tsv"), delimiter="\t")})
log(f"{len(iv)} intervals")
rec = {}
for s in ("PAN010", "PAN011", "PAN027", "PAN028"):
    for h in (1, 2):
        f = V / f"{s}_hap{h}.v1.3.1_to_v1.3.2.vcf.gz"
        out = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS0\t%END\n", str(f)], check=True, capture_output=True, text=True).stdout.split("\n")
        rows = [l.split("\t") for l in out if l]
        for c, a, b in rows: rec.setdefault((s, h, c.split(".")[1]), []).append((int(a), int(b)))
        log(f"{f.name}: {len(rows)} records")
print("run_id\trole\tregion_v131\tvcf_records")
for run, role, reg in iv:
    n, ab = reg.rsplit(":", 1); s, h, c = n.split("#"); a, b = map(int, ab.split("-"))
    k = sum(1 for x, y in rec.get((s, int(h), c), []) if x < b and y > a)
    print(f"{run}\t{role}\t{reg}\t{k}")
log(f"done, {sum(1 for _ in iv)} rows")
