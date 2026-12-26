"""misplaced reads against similarity: Spearman correlation over all pairs of PHRs on different chromosomes between the Jaccard similarity and the rate at which reads of one PHR are placed on the other (mean of the two directions).
usage: misplaced_reads_similarity.py MISASSIGN_TSV (sim_hic_null.py) SEQLEVEL_TSV PHR_BED; the bed gives the name of the end of every PHR sequence (- = one haplotype, the end is in the name)"""
import collections, csv, re, sys, numpy as np
from scipy.stats import spearmanr
mis_f, sq_f, bed_f = sys.argv[1:]; arm = lambda e: re.sub(r"_(MATERNAL|PATERNAL)", "", e); rows = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
mis = collections.defaultdict(float)
for r in rows(mis_f):
    if arm(r["end_a"]) != arm(r["end_b"]): mis[frozenset((r["end_a"], r["end_b"]))] += float(r["rate"]) / 2
bed = {(l.split("\t")[0], int(l.split("\t")[1])): l.rstrip("\n").split("\t")[3] for l in open(bed_f)} if bed_f != "-" else None  # chr10_parm
def end(s):
    if bed is None: c, a = s.split("_")[-2:]; return f"{c}_{a[0]}"
    h, rest = s.split("#")[1], s.split("#")[2]; c, rg = rest.split("_")[0].split(":"); s0 = int(rg.split("-")[0])
    for n in (f"{c}_{'PATERNAL' if h == '1' else 'MATERNAL'}", c):
        if (n, s0) in bed: return bed[n, s0]
    raise SystemExit(f"FATAL {s} not in {bed_f}")
X = [(mis.get(frozenset((end(r["seq_a"]), end(r["seq_b"]))), 0.0), float(r["jaccard"])) for r in rows(sq_f)]; a = np.array(X); used = {frozenset((end(r["seq_a"]), end(r["seq_b"]))) for r in rows(sq_f)}
print(mis_f.split("/")[-1], "pairs", len(a), "| rho", round(float(spearmanr(a[:, 0], a[:, 1])[0]), 5), "| pairs with misplaced reads", int((a[:, 0] > 0).sum()), "with similarity 0:", int(((a[:, 0] > 0) & (a[:, 1] == 0)).sum()), "of", int((a[:, 1] == 0).sum()), "| misplaced pairs that are not in the table", len(set(mis) - used), "| mean rate by Jaccard 0, to .05, to .2, to .5, above:", " ".join(f"{100 * a[(a[:, 1] > lo) & (a[:, 1] <= hi), 0].mean():.4f}%" if ((a[:, 1] > lo) & (a[:, 1] <= hi)).any() else "-" for lo, hi in ((-1, 0), (0, .05), (.05, .2), (.2, .5), (.5, 1))))
