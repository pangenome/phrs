#!/usr/bin/env python3
"""Lane B round 2: recover the simulated-molecule (simulated read) identity of every row of
the `true` contact tables of the four PHR maps (porec, cifi, hg002hic, chm13, certain/review/fin3/tab_genome).

The committed npz true arrays do not store the simulated read name. We replay exactly the T loop of
scripts/hic/contact_certain_ratio.py table() on the same true read / check / truth tables and record
(files index, check read id) for every T row. Columns 0..6 are verified against the committed npz
`true` array (column 7, the REWEIGHT composition weight, is not used by the main read-weight fit).

Output: tables/r2_phr_true_molecules.npz with, per map, `trid_<map>` (int32, compact index of the
simulated molecule) and `T_<map>` (the reconstructed rows 0..6), plus `ok_<map>`.
"""
import collections, csv, os, random, sys
import numpy as np

sys.path.insert(0, "/home/erikg/phrs/scripts/hic")
import contact_certain_ratio as ccr

MAPS_TSV = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/certain/review/fin3/maps.genome.tsv"
TAB = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/certain/review/fin3/tab_genome"
OUT = "/home/erikg/phrs/reconciliation/lanes/B/tables/r2_phr_true_molecules.npz"
NAMES = ["porec", "cifi", "hg002hic", "chm13"]

rd = ccr.rd
arm = ccr.arm
KL = ccr.KL
EDGE = ccr.EDGE
place = ccr.place


def build_true(r):
    DD = {d["end"]: d for d in rd(r["domains"])}

    def dist(e, p):
        return max(0, p - int(DD[e]["phr_start"]) if e.endswith("_p") else int(DD[e]["phr_end"]) - p)

    def cls(a, p, b, q):
        return KL[frozenset((int(np.searchsorted(EDGE, dist(a, p), "right")),
                             int(np.searchsorted(EDGE, dist(b, q), "right"))))]

    A = sorted({arm(e) for e in DD})
    ix = {a: i for i, a in enumerate(A)}
    n = len(A)

    def code(a, b):
        i, j = ix[arm(a)], ix[arm(b)]
        return min(i, j) * n + max(i, j)

    size = {e: (int(d["phr_end"]) - int(d["phr_start"])) / 5000 for e, d in DD.items()}
    W = collections.defaultdict(list)
    for e, d in DD.items():
        W[d["chrom"]].append((int(d["phr_start"]), int(d["phr_end"]), e))

    def end(c, p, tol):
        return next((e for s, t, e in W[c] if s - tol <= p <= t + tol), None)

    tf, tc, tt = (r[k].split(",") for k in ("true_reads", "true_checks", "truth"))

    def rows(tabs, check):
        P = [(f, *x) for f, g in enumerate(tabs) for x in g]
        K = [k for c in check for k in rd(c)]
        if len(P) != len(K):
            P = [P[i] for i in sorted(random.Random(1).sample(range(len(P)), len(K)))]
        assert all(p[3] == k["end_a"] and p[5] == k["end_b"] for p, k in zip(P, K)), \
            f"{r['name']} {check}: reads and check do not match"
        return P, K

    T = []
    tids = []
    tidmap = {}
    none = 0
    for fi, (g, c, t) in enumerate(zip(tf, tc, tt if tt != ["-"] else ["-"] * len(tc))):
        print(f"  {r['name']} true file {fi}: monomers({g})", flush=True)
        gmono = ccr.monomers(g)
        P, K = rows([gmono], [c])
        pairs_of = {}
        if t != "-":
            for i, x in enumerate(rd(t), 1):
                x = [z.split(":") for z in x["monomers"].split(",")]
                if len(x) == 2 and x[0][0] != x[1][0]:
                    pairs_of[f"r{i}"] = [(end(c_, sum(map(int, s.split("-"))) // 2, 2000),
                                          sum(map(int, s.split("-"))) // 2) for c_, s, _ in x]
        for (_, read, m, a, p, b, q, *_), k in zip(P, K):
            v = k["read"].split(":")
            tr = pairs_of.get(k["read"]) if t != "-" else \
                [(end(v[1], int(v[2]), 300), int(v[2])), (end(v[4], int(v[5]), 300), int(v[5]))] \
                if v[1] != v[4] else None
            if not tr or tr[0][0] is None or tr[1][0] is None or arm(tr[0][0]) == arm(tr[1][0]):
                none += 1
                continue
            (u, up), (w, wp) = tr
            same = arm(a) == arm(b)
            T.append(((-1 if same else code(a, b)), (0 if same else cls(a, p, b, q)),
                      int(k["extra_edits"]) if max(int(k["edits_a"]), int(k["edits_b"])) <= 10 else -1,
                      code(u, w), cls(u, up, w, wp), size[u] * size[w], place(k)))
            key = (fi, k["read"])
            tids.append(tidmap.setdefault(key, len(tidmap)))
    print(f"  {r['name']}: T rows {len(T)}, simulated molecules {len(tidmap)}, left out {none}", flush=True)
    return np.array(T, float), np.array(tids, np.int32)


def main():
    maps = {r["name"]: r for r in csv.DictReader(open(MAPS_TSV), delimiter="\t")}
    out = {}
    check_rows = []
    for name in NAMES:
        print(f"== {name}", flush=True)
        T, trid = build_true(maps[name])
        z = np.load(f"{TAB}/{name}.npz")
        To = z["true"]
        ok = (T.shape[0] == To.shape[0]) and bool(np.allclose(T, To[:, :7], equal_nan=True))
        if not ok:
            print(f"  MISMATCH {name}: rows {T.shape} vs {To.shape}", flush=True)
            if T.shape[0] == To.shape[0]:
                for j in range(7):
                    d = np.abs(T[:, j] - To[:, j])
                    print(f"    col {j}: maxdiff {np.nanmax(d)} ndiff {int((d > 0).sum())}", flush=True)
        else:
            print(f"  OK cols 0..6 match committed true array ({T.shape[0]} rows)", flush=True)
        out[f"trid_{name}"] = trid
        out[f"T_{name}"] = T
        out[f"ok_{name}"] = np.array([ok])
        check_rows.append(dict(map=name, n_T_rows=int(T.shape[0]),
                               n_molecules=int(len(np.unique(trid))),
                               max_abs_diff_cols0_6=(float(np.max(np.abs(T - To[:, :7]))) if T.shape[0] == To.shape[0] else np.nan),
                               cols0_6_match=ok,
                               T_molecules_U0=int(len(np.unique(trid[To[:, 6] >= 0]))),
                               T_molecules_U1=int(len(np.unique(trid[To[:, 6] >= 1]))),
                               T_molecules_U3=int(len(np.unique(trid[To[:, 6] >= 3])))))
    np.savez_compressed(OUT, **out)
    with open(OUT.replace(".npz", "_check.tsv"), "w") as f:
        w = csv.DictWriter(f, fieldnames=list(check_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(check_rows)
    print("wrote", OUT)
    print("wrote", OUT.replace(".npz", "_check.tsv"))


if __name__ == "__main__":
    main()
