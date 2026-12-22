#!/usr/bin/env python3
"""R5-L152: would the zygotic genome activation (ZGA, R-HSA-9819196) enrichment of the CHM13 copy-number-aware test survive in
a haplotype with fewer DUX4 copies? We redo the exact hypergeometric upper tail of the V7 test (v7_copy_enrichment.py) for the
ZGA term with D DUX4 copies in the PHR target instead of CHM13's 65 (all 65 PHR ZGA copies are DUX4), changing only D:
a = D, K = K_IN - 65 + D, N = N_IN - 65 + D, non-PHR term copies c = 50; global Holm for the top-ranked term = p x 31,235
hypotheses. Then we count the DUX4 copies at 4q plus 10q of every haplotype with both flanks (dux4_copies_per_window.tsv).
usage: zga_dux4_copy_threshold.py DUX4_COPIES_TSV K_IN N_IN P_V7 [CALLS_TSV]  (paper: K_IN 173, N_IN 31893,
P_V7 5.3381446529891515e-121, CALLS_TSV w500final33.f773342.calls.tsv: only the windows of its flanks, first column, are counted)"""
import collections, statistics as st, sys
K_IN, N_IN, P_V7 = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
CALLS = sys.argv[5] if len(sys.argv) > 5 else None
from scipy.stats import hypergeom
N0, K0, A0, C, H = N_IN, K_IN, 65, 50, 31235
def test(a):
    K, N = K0 - A0 + a, N0 - A0 + a
    p = hypergeom.sf(a - 1, N, a + C, K)
    return p, min(1.0, p * H), (a / K) / (C / (N - K))
p0 = test(A0)[0]; print(f"check: CHM13 (D = 65, K = {K0}, N = {N0}) p {p0:.4g} (V7 table {P_V7:.4g})")
if abs(p0 / P_V7 - 1) > 1e-3: sys.exit(f"p {p0} differs from the V7 table {P_V7}")
for a in (65, 45, 30, 20, 15, 10, 8, 6, 5, 4, 3, 2, 1):
    p, h, f = test(a); print(f"D {a}\tfold {f:.1f}\tp {p:.3g}\tHolm {h:.3g}")
thr = min(a for a in range(1, A0 + 1) if test(a)[1] <= 0.05)
print(f"smallest D with global Holm <= 0.05: {thr}")
keep = {l.rstrip("\n").split("\t")[0] for l in open(CALLS)} if CALLS else None
d = collections.defaultdict(dict); nw = nk = 0
for l in open(sys.argv[1]):
    f, arm, n = l.rstrip("\n").split("\t"); nw += 1
    if keep is not None and f not in keep: continue
    nk += 1; h = "#".join(f.split("#")[:2]); d[h][arm] = d[h].get(arm, 0) + int(n)
print(f"DUX4 windows {nw}, counted {nk}" + (f" (in {CALLS.split('/')[-1]})" if keep is not None else ""))
both = [v["chr4_qarm"] + v["chr10_qarm"] for v in d.values() if "chr4_qarm" in v and "chr10_qarm" in v]
print(f"haplotypes with both 4q and 10q flanks {len(both)} of {len(d)}; 4q + 10q DUX4 copies median {st.median(both)}, min {min(both)}, max {max(both)}; below {thr}: {sum(x < thr for x in both)}")
