#!/usr/bin/env python3
"""R1-M8 5 Mb rerun of the saturated ends: lists for flank5mb_wfmash_split.sbatch (-F 0.01) on the 5 Mb flanks.
500 kb and 5 Mb flank names (SAMPLE#HAP#CONTIG:START-END_chrN_[pq]arm) share the telomere-side coordinate: START for p flanks,
END for q flanks; the key keeps that one.
Writes OUT.queries.txt (5 Mb names of the KEEP flanks), OUT.targets.txt (5 Mb names of the flanks whose PHR in CALLS reaches
FLANK_LEN) and OUT.pilot.txt (N_PILOT of the targets sampled with SEED).
usage: make_sat5mb_lists.py CALLS_TSV KEEP_TXT FAI_5MB FLANK_LEN N_PILOT SEED OUT_PREFIX"""
import csv, random, re, sys
calls, keep, fai, flen, npil, seed, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
def key(n):
    m = re.match(r"^(.+):(\d+)-(\d+)_(chr[0-9XY]+_([pq])arm)$", n)
    if not m: sys.exit(f"FATAL name not parsed: {n}")
    return (m.group(1), m.group(4), m.group(2) if m.group(5) == "p" else m.group(3))
f5 = {}
for l in open(fai):
    n = l.split("\t")[0]; k = key(n)
    if k in f5: sys.exit(f"FATAL two 5 Mb flanks with key {k}")
    f5[k] = n
kp = [l.strip() for l in open(keep) if l.strip()]
miss = [n for n in kp if key(n) not in f5]
if miss: sys.exit(f"FATAL {len(miss)} KEEP flanks without a 5 Mb flank, e.g. {miss[:3]}")
q = [f5[key(n)] for n in kp]
sat = sorted(f5[key(r["seq"])] for r in csv.DictReader(open(calls), delimiter="\t") if r["region_start"] != "." and int(r["region_end"]) - int(r["region_start"]) >= flen)
if not set(sat) <= set(q): sys.exit("FATAL saturated flanks outside KEEP")
pil = sorted(random.Random(seed).sample(sat, npil))
for s, v in (("queries", q), ("targets", sat), ("pilot", pil)): open(f"{out}.{s}.txt", "w").write("\n".join(v) + "\n")
print(f"5 Mb flanks {len(f5)}, KEEP {len(kp)} -> queries {len(q)}; saturated targets {len(sat)}; pilot {len(pil)}: {pil}")
