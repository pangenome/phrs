"""Do copies on different arms of one community behave as a single pool of alleles?
For every flank (target) and every 10 kb bin from the telomere: divergence (X / (= + X)) to every other flank of the same community, split into same arm and other arm.
Per bin one record per query (the one with most aligned bases), at least 5 kb of = + X. Output per target and bin (bin -1 = whole flank, summed over the bins, at least 100 kb):
n and mean and median divergence to same-arm and other-arm flanks, and the share of other-arm flanks among the nearest ones (ties shared).
usage: pool_scan.py COMMUNITY ASSIGNMENTS KEEP PAFDIR THREADS > out.tsv"""
import sys, re, gzip, os, time, numpy as np, multiprocessing as mp
com, asg, keepf, pdir, th = sys.argv[1:6]; B, L = 10000, 500000; NB = L // B; edges = np.arange(0, L + 1, B, dtype=float)
arms = {f[0] for f in (l.split("\t") for l in open(asg)) if f[1] == com}
arm = lambda w: re.search(r"_(chr\w+_[pq])arm$", w).group(1)
keep = {l.strip() for l in open(keepf)}; mine = sorted(w for w in keep if arm(w) in arms); ms = set(mine)
xy = {}
for w in keep:
    if "_chrX_" in w or "_chrY_" in w: xy.setdefault(w.split("#")[0], set()).add((w.split("#")[1], arm(w)[:4]))
sex = {s: "M" if any(c == "chrY" for _, c in v) else "F" if len({h for h, _ in v}) == 2 else "?" for s, v in xy.items()}
mine = sorted(w for w in mine if sex[w.split("#")[0]] != "?"); ms = set(mine)
TARGETS = [w for w in mine if sex[w.split("#")[0]] == "F"]; lab = lambda w: sex[w.split("#")[0]]
CG = re.compile(r"(\d+)([=XIDM])")
def one(w):
    f = f"{pdir}/hprcv2.1Mb.telo_500kb_trimmed.all-vs-{re.sub(r'[:#-]', '_', w)}.paf.gz"
    if not os.path.exists(f): return w, None, 0
    M, X, bad = {}, {}, 0
    for l in gzip.open(f, "rt"):
        c = l.rstrip("\n").split("\t"); q = c[0]
        if q not in ms or q == w: continue
        ops = CG.findall(next(x for x in c[12:] if x.startswith("cg:Z:")))
        n = np.array([int(a) for a, _ in ops]); o = np.array([b for _, b in ops])
        pos = np.concatenate(([0], np.cumsum(np.where(o != "I", n, 0)))) + int(c[7])
        if pos[-1] != int(c[8]): bad += 1; continue
        cm, cx = (np.diff(np.interp(edges, pos[k], v[k])) for v in (np.concatenate(([0], np.cumsum(np.where(o == s, n, 0)))) for s in "=X") for k in [np.concatenate((np.diff(pos) > 0, [True]))])
        if q not in M: M[q], X[q] = np.zeros(NB), np.zeros(NB)
        b = cm + cx > M[q] + X[q]; M[q][b], X[q][b] = cm[b], cx[b]
    if not M: return w, [], bad
    Q = list(M); m, x = np.array([M[q] for q in Q]), np.array([X[q] for q in Q]); own = lab(w); same = np.array([lab(q) == own for q in Q])
    if w.endswith("_qarm"): m, x = m[:, ::-1], x[:, ::-1]
    ok = m + x >= 5000; out = []
    for b in range(-1, NB):
        if b < 0: a, y = (m * ok).sum(1), (x * ok).sum(1); k = a + y >= 100000
        else: a, y, k = m[:, b], x[:, b], ok[:, b]
        s, t = k & same, k & ~same
        if s.sum() < 5 or t.sum() < 5: continue
        d = np.full(len(Q), np.inf); d[k] = y[k] / (a + y)[k]; near = k & (np.abs(d - d[k].min()) < 1e-6)
        out.append((w, own, b, s.sum(), t.sum(), f"{d[s].mean():.6f}", f"{d[t].mean():.6f}", f"{np.median(d[s]):.6f}", f"{np.median(d[t]):.6f}", f"{near[t].sum() / near.sum():.4f}", *(f"{v:.6f}" for v in np.quantile(d[s], (.1, .9))), *(f"{v:.6f}" for v in np.quantile(d[t], (.1, .9)))))
    return w, out, bad
if __name__ == "__main__":
    log = lambda s: sys.stderr.write(f"[{time.strftime('%F %T %Z')}] {s}\n"); log(f"{com}: arms {sorted(arms)}, {len(TARGETS)} flanks of women, {len(mine) - len(TARGETS)} of men, individuals " + str({k: list(sex.values()).count(k) for k in "MF?"}))
    print("window arm bin n_same n_other mean_same mean_other median_same median_other nearest_other_share p10_same p90_same p10_other p90_other".replace(" ", "\t"))
    miss = bad = 0
    with mp.Pool(int(th)) as p:
        for i, (w, out, b) in enumerate(p.imap(one, TARGETS), 1):
            miss += out is None; bad += b
            for r in out or []: print(*r, sep="\t")
            if i % 200 == 0: log(f"{i} flanks")
    log(f"done {len(mine)} flanks, {miss} without a PAF, {bad} records whose CIGAR does not span the target interval")
