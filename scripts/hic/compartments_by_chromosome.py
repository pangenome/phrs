"""First eigenvector of a Hi-C map per chromosome as hicPCA of HiCExplorer 3.7.4 computes it (method dist_norm, same functions), but with one chromosome in memory at a time: hicPCA uses only the contacts within the chromosome.
usage: compartments_by_chromosome.py MCOOL RESOLUTION DOMAINS_TSV OUT_BEDGRAPH [KNOWN_BEDGRAPH]   (chromosomes of the domain table, KNOWN_BEDGRAPH: output of hicPCA to compare with)"""
import csv, sys, time, cooler, numpy as np
from scipy import linalg
from scipy.sparse import csr_matrix
from hicexplorer.utilities import convertNansToZeros, convertInfsToZeros, obs_exp_matrix_non_zero
mc, res, dom, out, *known = sys.argv[1:]; clr = cooler.Cooler(f"{mc}::/resolutions/{res}"); need = {x["chrom"] for x in csv.DictReader(open(dom), delimiter="\t")}; assert "weight" in clr.bins().columns; K = {}
for l in open(known[0]) if known else (): c, s, e, v = l.split(); K.setdefault(c, []).append(float(v))
worst = 0
with open(out, "w") as o:
    for c in (c for c in clr.chromnames if c in need):
        t = time.time(); m = clr.matrix(balance=True, sparse=True).fetch(c).tocsr(); m.data[~np.isfinite(m.data)] = 0; m.eliminate_zeros(); x = csr_matrix(obs_exp_matrix_non_zero(m, False)).todense()
        z = np.cov(x); z = convertNansToZeros(csr_matrix(z)).todense(); z = convertInfsToZeros(csr_matrix(z)).todense(); v = np.real(linalg.eig(z)[1][:, 0]); b = clr.bins().fetch(c)
        for s, e, y in zip(b["start"], b["end"], v): print(c, s, e, f"{y:.12f}", sep="\t", file=o)
        if known: k = np.array(K[c]); d = min(abs(k - v).max(), abs(k + v).max()); worst = max(worst, d)
        print(f"{c}: {len(b)} bins, {time.time() - t:.0f} s" + (f", largest difference from hicPCA {d:.2e} (sign free), correlation {abs(np.corrcoef(k, v)[0, 1]):.6f}" if known else ""), file=sys.stderr, flush=True)
if known: print("largest difference over all chromosomes", worst, file=sys.stderr)
