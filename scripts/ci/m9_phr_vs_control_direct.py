#!/usr/bin/env python3
"""R1-M9: PHR copies against the matched duplications directly, for each term enriched in PHRs.

For a term carried by a of the 173 annotated copies in PHRs and b of the 397 in the 155 control duplications: one-sided Fisher exact test
(larger share in PHRs), Holm over the terms enriched in PHRs. The two sets of loci must not share a base.
The terms were chosen for their excess in PHRs and the copies of one family are not independent.
usage: m9_phr_vs_control_direct.py OUT_TSV   (run from the repository root)"""
import csv, sys, time
from scipy.stats import fisher_exact

COMP = "paper_prep/_brainstorming/chm13_copy_enrichment/ontology_final/m9/M9_SD_COMPARISON.tsv"
LOCI, BED, ALPHA = "paper_prep/_brainstorming/matched_sd_control/final33/chm13_msd_cen_c0.25.pairs.tsv", "data/chm13.phrs.final.bed", 0.05
log = lambda *m: print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), *m, file=sys.stderr, flush=True)
tsv = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
log("start", sys.argv, "alpha", ALPHA)
loci = {(r["chr" + s], int(r["start" + s]), int(r["end" + s])) for r in tsv(LOCI) if r["set"] == "control" for s in "AB"}
phr = [(f[0], int(f[1]), int(f[2])) for f in (l.split("\t") for l in open(BED))]
shared = [(l, p) for l in loci for p in phr if l[0] == p[0] and l[1] < p[2] and p[1] < l[2]]
log(f"{len(loci)} control loci, {len(phr)} PHRs, {len(shared)} overlaps")
if shared: sys.exit(f"control loci overlap PHRs: {shared}")
rows = tsv(COMP); terms = [r for r in rows if r["PHR_supported"] == "1"]
log(f"{COMP}: {len(rows)} terms, {len(terms)} enriched in PHRs kept, {len(rows) - len(terms)} not enriched dropped")
res = []
for r in terms:
    a, K, b, M = (int(r[k]) for k in ("PHR_a", "PHR_K", "SD_CTRL_a", "SD_CTRL_K"))
    res.append([fisher_exact([[a, K - a], [b, M - b]], alternative="greater")[1], r, a, K, b, M])
res.sort(key=lambda x: (x[0], x[1]["term_id"], x[1]["relation"])); holm = 0
with open(sys.argv[1], "w") as o:
    print("collection", "relation", "term_id", "term_name", "phr_copies", "phr_total", "control_copies", "control_total", "phr_largest_family", "fisher_p", "holm_p", "significant", sep="\t", file=o)
    for i, (p, r, a, K, b, M) in enumerate(res):
        holm = max(holm, min(1, p * (len(res) - i)))
        print(r["collection"], r["relation"], r["term_id"], r["term_name"], a, K, b, M, r["PHR_largest_family"], f"{p:.6g}", f"{holm:.6g}", int(holm <= ALPHA), sep="\t", file=o)
out = tsv(sys.argv[1]); sig = [r for r in out if r["significant"] == "1"]
log(f"{sum(a * M > b * K for _, _, a, K, b, M in res)} of {len(res)} terms on a larger share of the PHR copies, {len(sig)} significant, largest families {sorted({r['phr_largest_family'] for r in sig})}")
