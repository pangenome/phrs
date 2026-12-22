#!/usr/bin/env python3
"""Conversion scan in 2 kb bins of telomere distance, kept per position of both arms (same rule as conversion_scan.py: record with most aligned bases, >= 75% of the bin, >= 20 copies, upper middle value, difference >= 0.25%).
Output, one row per arm, telomere bin, other arm and median telomere bin of its copies: windows compared, windows closer to the other arm, both counts again for windows in which at least 75% of the allelic copies lie
within 20 kb of the same telomere distance, and the sums of the median divergence to the own and to the other arm. Rows with other = ANY hold each window once: closer to at least one other arm, and the lowest median.
usage: two_way_scan.py LIST KEEP|- OUT"""
import gzip, sys, time
import numpy as np
lst, keepf, out = sys.argv[1:]; BIN = 2000
keep = None if keepf == "-" else set(open(keepf).read().split()); T0 = time.time()
arm = lambda n: n[n.rindex("_chr") + 1:]
DEL = str.maketrans("", "", "0123456789"); SP = str.maketrans("=XIDM", "     ")
def U(v): return v[len(v) // 2]
AG = {}; o = open(out, "w"); o.write("arm\ttelomere_bin\tother\tother_bin\tn\tn_pass\tn_same_place\tn_pass_same_place\tsum_own\tsum_other\n"); nrec = nskip = 0
for p in open(lst).read().split():
    best = {}; tgt = None
    with gzip.open(p, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t"); q = f[0]
            if keep is not None and q not in keep: nskip += 1; continue
            tgt = f[5]; L = int(f[6])
            if q == tgt: continue
            cg = next(x for x in f[12:] if x.startswith("cg:Z:"))[5:]; nrec += 1
            op = np.frombuffer(cg.translate(DEL).encode(), dtype="S1"); n = np.array(cg.translate(SP).split(), dtype=np.int64)
            if (op == b"M").any(): sys.exit("FATAL M in CIGAR")
            tf = np.concatenate(([0], np.cumsum(n * (op != b"I")))) + int(f[7]); qf = np.concatenate(([0], np.cumsum(n * (op != b"D")))); fop, fn = op, n
            if qf[-1] != int(f[3]) - int(f[2]): sys.exit("FATAL CIGAR query length")
            k = op != b"I"; op, n = op[k], n[k]
            t = np.concatenate(([0], np.cumsum(n))) + int(f[7])
            if t[-1] != int(f[8]): sys.exit(f"FATAL CIGAR end {t[-1]} against {f[8]}")
            isx, isa = (op == b"X").astype(np.int64), (op != b"D").astype(np.int64)
            cx, ca = np.concatenate(([0], np.cumsum(n * isx))), np.concatenate(([0], np.cumsum(n * isa)))
            b0, b1 = int(t[0]) // BIN, (int(t[-1]) - 1) // BIN
            B = np.clip(np.arange(b0, b1 + 2) * BIN, t[0], t[-1]); i = np.minimum(np.searchsorted(t, B, "right") - 1, len(n) - 1)
            X = np.diff(cx[i] + (B - t[i]) * isx[i]); A = np.diff(ca[i] + (B - t[i]) * isa[i])
            mid = np.clip(np.arange(b0, b1 + 1) * BIN + BIN // 2, t[0], t[-1] - 1); j = np.searchsorted(tf[:-1], mid, "right") - 1
            qo = qf[j] + (mid - tf[j]) * (fop[j] != b"D"); qp = int(f[2]) + qo if f[4] == "+" else int(f[3]) - 1 - qo; qd = qp if q.endswith("parm") else int(f[1]) - 1 - qp
            for b, a, x, w in zip(range(b0, b1 + 1), A.tolist(), X.tolist(), qd.tolist()):
                d = best.setdefault(b, {}); c = d.get(q)
                if c is None or a > c[0]: d[q] = (a, x, w)
    me = arm(tgt)
    for b in range((L + BIN - 1) // BIN):
        size = min(BIN, L - b * BIN); g = {}
        for q, (a, x, w) in best.get(b, {}).items():
            if 4 * a >= 3 * size: g.setdefault(arm(q), []).append((x / a, w))
        for v in g.values(): v.sort()
        al = g.pop(me, []); g = {y: v for y, v in g.items() if len(v) >= 20}
        if len(al) < 20 or not g: continue
        td = b * BIN + size // 2 if me.endswith("parm") else L - 1 - (b * BIN + size // 2); A = al[len(al) // 2][0]; near = 4 * sum(abs(w - td) <= 20000 for _, w in al) >= 3 * len(al)
        rows = [(y, sorted(w for _, w in v)[len(v) // 2] // BIN, U(v)[0]) for y, v in g.items()]; rows.append(("ANY", -1, min(d for _, _, d in rows)))
        for y, dy, d in rows:
            c = int(A - d >= 0.0025 - 1e-12); z = AG.setdefault((me, td // BIN, y, dy), [0, 0, 0, 0, 0., 0.]); z[0] += 1; z[1] += c; z[2] += near; z[3] += near and c; z[4] += A; z[5] += d
for (a, b, y, d), z in AG.items(): o.write(f"{a}\t{b}\t{y}\t{d}\t" + "\t".join(map(str, z[:4])) + f"\t{z[4]:.8f}\t{z[5]:.8f}" + "\n")
o.close(); print(f"records {nrec} skipped {nskip} seconds {time.time() - T0:.0f}")
