"""Second, independent implementation of pool_scan.py (per-base expansion of the CIGAR, 1 kb counts) with other analysis choices.
Per setting: share of cases in which the most similar flank lies on another arm, and the share expected from the numbers of flanks; mean over targets and bins per arm, then over arms.
usage: pool_check.py COMMUNITY ASSIGNMENTS KEEP PAFDIR THREADS"""
import sys, re, gzip, random, collections as C, numpy as np, multiprocessing as mp
com, asg, keepf, pdir, th = sys.argv[1:6]; KB = 500
A = [l.split("\t")[0].replace("_p", "_parm").replace("_q", "_qarm") for l in open(asg) if l.split("\t")[1] == com]
F = [w for w in open(keepf).read().split() if any(w.endswith("_" + a) for a in A)]; arm = {w: w[w.rindex("_chr") + 1:] for w in F}
v = list(arm.values()); random.Random(7).shuffle(v); perm = dict(zip(F, v))
# name: bin kb, minimum aligned share, one record per bin (True) or best record per 1 kb (False), labels, leave out the same individual
S = {"as published": (10, .5, True, arm, False), "best record per 1 kb": (10, .5, False, arm, False), "min 80% aligned": (10, .8, True, arm, False), "5 kb bins": (5, .5, True, arm, False),
     "20 kb bins": (20, .5, True, arm, False), "50 kb bins": (50, .5, True, arm, False), "without own individual": (10, .5, True, arm, True), "shuffled arm labels": (10, .5, True, perm, False)}
code = np.zeros(256, np.int8); code[ord("=")] = 1; code[ord("X")] = 2
def one(w):
    rec = C.defaultdict(list)
    with gzip.open(f"{pdir}/hprcv2.1Mb.telo_500kb_trimmed.all-vs-{w.translate(str.maketrans(':#-', '___'))}.paf.gz", "rb") as f:
        for l in f:
            c = l.split(b"\t"); q = c[0].decode()
            if q == w or q not in arm: continue
            g = l[l.index(b"cg:Z:") + 5:].split()[0]; a = np.frombuffer(g, np.uint8); e = np.flatnonzero(a > 57)
            n = np.array(re.split(rb"[=XID]", g)[:-1]).astype(np.int64); o = a[e]; k = o != ord("I")
            base = np.repeat(code[o[k]], n[k]); s = int(c[7]); kb = (s + np.arange(len(base))) // 1000
            rec[q].append(np.stack([np.bincount(kb[base == i], minlength=KB)[:KB] for i in (1, 2)]).astype(np.int32))
    out = []
    if not rec: return out
    if w.endswith("_qarm"): rec = {q: [r[:, ::-1] for r in v] for q, v in rec.items()}
    Q = list(rec)
    for name, (b, mn, per, lab, noself) in S.items():
        T = np.zeros((len(Q), 2, KB // b))
        for i, q in enumerate(Q):
            R = np.array(rec[q])
            if per: R = R.reshape(len(R), 2, KB // b, b).sum(3)
            j = R.sum(1).argmax(0); R = np.take_along_axis(R, j[None, None, :], 0)[0]
            T[i] = R if per else R.reshape(2, KB // b, b).sum(2)
        oth = np.array([lab[q] != lab[w] for q in Q]); use = np.array([not noself or q.split("#")[0] != w.split("#")[0] for q in Q]); al = T.sum(1)
        for x in range(KB // b):
            k = use & (al[:, x] >= mn * b * 1000)
            if (k & oth).sum() < 5 or (k & ~oth).sum() < 5: continue
            d = T[k, 1, x] / al[k, x]; near = d <= d.min() + 1e-6
            out.append((name, lab[w], oth[k][near].mean(), oth[k].mean()))
    return out
if __name__ == "__main__":
    t = C.defaultdict(lambda: C.defaultdict(lambda: [0, 0., 0.]))
    with mp.Pool(int(th)) as p:
        for o in p.imap_unordered(one, F, 4):
            for n, a, x, y in o: z = t[n][a]; z[0] += 1; z[1] += x; z[2] += y
    for n in S:
        o, e = (np.mean([z[i] / z[0] for z in t[n].values()]) for i in (1, 2)); print(com, n, len(F), sum(z[0] for z in t[n].values()), f"{100 * o:.1f}", f"{100 * e:.1f}", f"{o / e:.2f}", sep="\t")
