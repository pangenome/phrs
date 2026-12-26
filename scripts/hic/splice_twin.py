#!/usr/bin/env python3
"""A real map whose contacts within and between the chromosome ends come from a simulated map (known-answer test of subtract_artefact.py): every pixel with
both bins in the windows (PHR and flank of each end, where the simulation draws its reads) is dropped from the real matrix and the simulated pixels with both bins there are added. usage: splice_twin.py DOMAINS_TSV TWIN_MCOOL REAL_MCOOL OUT_COOL"""
import sys, cooler, numpy as np, pandas as pd
log = lambda *m: print(*m, file=sys.stderr, flush=True)
D = pd.read_csv(sys.argv[1], sep="\t"); T, R = (cooler.Cooler(f"{p}::resolutions/5000") for p in sys.argv[2:4])
if dict(T.chromsizes) != dict(R.chromsizes): sys.exit("FATAL different chromosomes")
nb = R.info["nbins"]; dom = np.zeros(nb, bool)
for _, d in D.iterrows(): lo, hi = R.extent(f"{d['chrom']}:{min(d['phr_start'], d['flank_start'])}-{max(d['phr_end'], d['flank_end'])}"); dom[lo:hi] = True
t = T.pixels()[:]; n_all = int(t["count"].sum()); t = t[dom[t["bin1_id"].values] & dom[t["bin2_id"].values]]; tk = t["bin1_id"].values.astype(np.int64) * nb + t["bin2_id"].values; tc = t["count"].values.astype(np.int64); st = dict(real=0, dropped=0, out=0); i = 0; N = R.info["nnz"]; S = 20000000
def chunks():
    global i
    for lo in range(0, N, S):
        c = R.pixels()[lo:lo + S]; b1, b2, x = c["bin1_id"].values, c["bin2_id"].values, c["count"].values.astype(np.int64); st["real"] += x.sum(); k = ~(dom[b1] & dom[b2]); st["dropped"] += x[~k].sum()
        key = b1.astype(np.int64) * nb + b2; j = len(tk) if lo + S >= N else np.searchsorted(tk, key[-1], side="right")
        K = np.concatenate([key[k], tk[i:j]]); X = np.concatenate([x[k], tc[i:j]]); i = j; u, v = np.unique(K, return_inverse=True); y = np.bincount(v, weights=X).astype(np.int64); st["out"] += y.sum()
        yield pd.DataFrame({"bin1_id": u // nb, "bin2_id": u % nb, "count": y})
cooler.create_cooler(sys.argv[4], R.bins()[["chrom", "start", "end"]][:], chunks(), ordered=True)
log(f"real contacts {st['real']}, dropped in the windows {st['dropped']}, simulated {n_all}, of them in the windows and added {tc.sum()}, written {st['out']}")
if st["out"] != st["real"] - st["dropped"] + tc.sum(): sys.exit("FATAL contacts lost")
