#!/usr/bin/env python3
"""Bootstrap of the arm-level Jaccard matrix over the GRAPH (jaccard_boot_matrices.py resamples the PHRs, so it cannot tell how much a community rests on a few parts of the graph).
The graph is cut in blocks of BLOCK bp along its sorted node order. In one replicate every block gets a random weight from the exponential distribution with mean 1 (Bayesian bootstrap, no PHR loses all of its
sequence), the length of a node is multiplied by the weight of its block, and the Jaccard similarity of all pairs of PHRs is computed again as odgi does: shared bp = sum over nodes of length x min(copies in a,
copies in b), divided by the bp of a + the bp of b - the shared bp. The arm distance is the mean of 1 - Jaccard over all ordered PHR pairs. Replicate 0 has all weights 1 and must equal the paper's arm matrix.
Block sizes in kb 10 100, 1,000 replicates each (block_bootstrap.log).
usage: jaccard_block_boot.py GFA PAPER_ARM_DIST_TSV BLOCK_BP N_REPS N_GPUS OUT_TSV_GZ (needs numpy and torch with CUDA)"""
import gzip, re, sys, time, os
import numpy as np, torch, torch.multiprocessing as mp
from multiprocessing import Pool
gfa, ref, B, nrep, ngpu, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
log = lambda m: print(time.strftime("%Y-%m-%d %H:%M:%S"), m, flush=True)

def steps(a):
    """nodes of one path and their copies"""
    off, n, name_end = a
    with open(gfa, "rb") as f: f.seek(off); x = f.read(n).split(b"\t")
    v = np.fromstring(x[2].translate(None, b"+-").decode(), sep=",", dtype=np.int64)
    if len(v) != x[2].count(b",") + 1: sys.exit(f"FATAL steps of {x[1]}")
    u, c = np.unique(v, return_counts=True); return x[1].decode(), u.astype(np.int32), c.astype(np.int32)

def load():
    ln, P, off = {}, [], 0
    with open(gfa, "rb") as f:
        for l in f:
            if l[:2] == b"S\t": x = l.split(b"\t", 3); ln[int(x[1])] = len(x[2].rstrip(b"\n"))
            elif l[:2] == b"P\t": P.append((off, len(l), 0))
            off += len(l)
    n = max(ln); L = np.zeros(n + 1, np.int64)
    for k, v in ln.items(): L[k] = v
    log(f"{len(ln):,} nodes, {L.sum():,} bp, {len(P):,} paths")
    with Pool(32) as p: R = p.map(steps, P, chunksize=20)
    return L, R

def features(L, R):
    """one column per node and per distinct number of copies v: a path is 1 if it has >= v copies; column length = node length x (v - previous v). Sum over columns = length x min(copies)."""
    node = np.concatenate([r[1] for r in R]); cnt = np.concatenate([r[2] for r in R]); path = np.repeat(np.arange(len(R), dtype=np.int32), [len(r[1]) for r in R])
    key = node.astype(np.int64) << 32 | cnt; lev = np.unique(key); ln, lv = lev >> 32, lev & 0xffffffff
    prev = np.where(np.r_[False, ln[1:] == ln[:-1]], np.r_[0, lv[:-1]], 0); w = L[ln] * (lv - prev); last = np.searchsorted(lev, key); first = np.searchsorted(ln, node)
    log(f"{len(node):,} path-node entries, {len(lev):,} columns, most copies of a node in a path {cnt.max():,}")
    return path, first.astype(np.int64), last.astype(np.int64), w, ln

def worker(g, todo, X, w, blk, nb, one, nA, q):
    dev = torch.device(f"cuda:{g}"); X = [x.to(dev) for x in X]; w = torch.tensor(w, dtype=torch.float32, device=dev); blk = torch.tensor(blk, device=dev); one = torch.tensor(one, dtype=torch.float64, device=dev); nA = torch.tensor(nA, device=dev)
    for rep in todo:
        t = time.time(); b = torch.ones(nb, device=dev) if rep == 0 else torch.tensor(np.random.default_rng([20261223, B, rep]).exponential(1, nb), dtype=torch.float32, device=dev)
        W = w * b[blk]; n = X[0].shape[0]; I = torch.zeros((n, n), dtype=torch.float64, device=dev); s = 0
        for x in X: f = x.float(); I += ((f * W[s:s + x.shape[1]]) @ f.T).double(); s += x.shape[1]
        d = I.diagonal().clone(); J = I / (d[:, None] + d[None, :] - I); M = one.T @ (1 - J) @ one / torch.outer(nA, nA)
        q.put((rep, M.cpu().numpy(), float(d.min()), time.time() - t))

if __name__ == "__main__":
    log(f"gfa {gfa}, reference {ref}, block {B} bp, replicates {nrep}, GPUs {ngpu}, out {out}")
    L, R = load(); arm = []
    for r in R:
        m = re.search(r"_(chr[0-9XY]+)_([pq])arm", r[0])
        if not m: sys.exit(f"FATAL no arm in {r[0]}")
        arm.append(f"{m[1]}_{m[2]}")
    rows = [l.rstrip("\n").split("\t") for l in open(ref)]; arms = [x[0] for x in rows[1:]]; cols = rows[0][-len(arms):]; paper = np.array([[float(v) for v in x[1:]] for x in rows[1:]])[:, [cols.index(a) for a in arms]]
    if sorted(set(arm)) != sorted(arms): sys.exit(f"FATAL arm sets differ: {sorted(set(arms) ^ set(arm))}")
    one = np.zeros((len(R), len(arms))); one[np.arange(len(R)), [arms.index(a) for a in arm]] = 1; nA = one.sum(0)
    path, first, last, w, node = features(L, R); nc = len(w); pos = np.r_[0, np.cumsum(L)][node]; blk = pos // B; nb = int(blk.max()) + 1; log(f"{nb} blocks")
    C = 32768; X = []
    ends = last + 1; T = np.zeros((len(R), 0), np.uint8)
    for s in range(0, nc, C):
        e = min(s + C, nc); k = (first < e) & (ends > s); D = np.zeros((len(R), e - s + 1), np.int16); a = np.maximum(first[k], s) - s; z = np.minimum(ends[k], e) - s
        np.add.at(D, (path[k], a), 1); np.add.at(D, (path[k], z), -1); X.append(torch.from_numpy(D[:, :-1].cumsum(1).astype(np.uint8)).share_memory_())
    log(f"{len(X)} chunks of columns, {sum(x.numel() for x in X) / 1e9:.1f} GB per GPU, values {sorted(set(int(x.max()) for x in X))}")
    ctx = mp.get_context("spawn"); q = ctx.Queue(); todo = list(range(nrep + 1)); ps = [ctx.Process(target=worker, args=(g, todo[g::ngpu], X, w, blk, nb, one, nA, q)) for g in range(ngpu)]; [p.start() for p in ps]
    res, iu = {}, np.triu_indices(len(arms))
    while len(res) < nrep + 1:
        try: rep, M, dmin, dt = q.get(timeout=600)
        except Exception: sys.exit(f"FATAL no result in 600 s, processes {[p.exitcode for p in ps]}")
        res[rep] = M
        if rep == 0:
            dev = np.abs(M - paper).max(); log(f"replicate 0 against the paper's arm matrix: max |difference| {dev:.3g}")
            if dev > 1e-6: [p.terminate() for p in ps]; sys.exit("FATAL replicate 0 differs from the paper")
        if rep < 4 or len(res) % 100 == 0: log(f"  {len(res)} replicates done, last {dt:.1f} s, shortest PHR after weighting {dmin:.0f} bp")
    [p.join() for p in ps]
    with gzip.open(out, "wt") as f:
        f.write("rep\t" + "\t".join(f"{arms[i]}|{arms[j]}" for i, j in zip(*iu)) + "\n")
        for rep in todo: f.write(f"{rep}\t" + "\t".join(f"{v:.8g}" for v in res[rep][iu]) + "\n")
    log(f"wrote {out}")
