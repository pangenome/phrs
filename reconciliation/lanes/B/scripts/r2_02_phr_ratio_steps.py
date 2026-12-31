#!/usr/bin/env python3
"""Lane B round 2, part 2: reproduce the four-map PHR ratio steps (UNIQUE=0/1/3) from
certain/review/fin3/tab_genome and decompose the attenuation into the real-contact filter (R)
and the simulated-exposure filter (T).

Outputs:
  tables/r2_phr_ratio_steps.tsv          actual ratios per map and joint, with reads, effective
                                         weights, simulated rows/molecules and committed values
  tables/r2_phr_exposure_decomposition.tsv  cross fits R_U x T_V for joint and per map
"""
import csv, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r2_phr_lib import (NAMES, OUTDIR, TAB_DIR, load_maps, fit_ratio, copy_map_with,
                        target_T_rows, TRID_NPZ)

RATIO_DIR = "/home/erikg/phrs/data/audit_sources/contact3d/ratio"


def committed_ratios():
    """Return {(level, U): (sim_ratio, third_ratio)} from committed main/more tables."""
    out = {}
    for U, fn in ((0, "main.tsv"), (1, "more.tsv"), (3, "more.tsv")):
        opt = "-" if U == 0 else f"UNIQUE={U}"
        for r in csv.reader(open(f"{RATIO_DIR}/{fn}"), delimiter="\t"):
            if len(r) < 7:
                continue
            maps, t, mode, weight, o, q, val = r[:7]
            if t != "3" or mode != "0" or weight != "read" or o != opt:
                continue
            if q not in ("sim_ratio", "third_ratio"):
                continue
            key = (maps, U)
            out.setdefault(key, {})[q] = float(val)
    return out


def map_label(names_tuple):
    return "+".join(names_tuple)


def write_tsv(path, hdr, rows):
    with open(path, "w") as f:
        w = csv.DictWriter(f, fieldnames=hdr, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{r[k]:.6g}" if isinstance(r.get(k), float) and np.isfinite(r[k])
                            else ("nan" if isinstance(r.get(k), float) else r.get(k)))
                        for k in hdr})


def main():
    t0 = time.time()
    com = None
    trid_npz = np.load(TRID_NPZ)
    maps = {}
    Tarr = {}
    trids = {}
    steps = []
    # actual maps at each U and actual ratio fits
    for U in (0, 1, 3):
        ms = load_maps(U)
        maps[U] = ms
        for i, n in enumerate(NAMES):
            z = np.load(f"{TAB_DIR}/{n}.npz")
            Tarr[n] = z["true"]
            trids[n] = trid_npz[f"trid_{n}"]
    comm = committed_ratios()

    # actual ratio steps: joint + per map
    for U in (0, 1, 3):
        ms = maps[U]
        fits = [("joint", ms, fit_ratio(ms))]
        for i, n in enumerate(NAMES):
            fits.append((n, [ms[i]], fit_ratio([ms[i]])))
        for level, mlist, r in fits:
            # counts / weights
            n_reads = sum(len(np.unique(m.rid.astype(np.int64))) for m in mlist)
            weight = sum(float(m.rw.sum()) for m in mlist)
            n_T_rows = sum(len(m.tq) for m in mlist)
            # simulated molecules entering model: unique trid among model T rows
            n_T_mol = 0
            for m in mlist:
                n = m.name
                k, tr_mod, *_ = target_T_rows(m, Tarr[n], trids[n], U)
                n_T_mol += len(np.unique(tr_mod))
            T_weight = sum(float(m.tw.sum()) for m in mlist)
            label = map_label(tuple(NAMES)) if level == "joint" else level
            c = comm.get((label, U), {})
            steps.append(dict(level=level, extra_edits=3, U=U, n_reads=int(n_reads),
                              effective_weight=weight, n_T_rows_model=int(n_T_rows),
                              n_T_molecules_model=int(n_T_mol), T_weight_model=T_weight,
                              ratio=r["ratio"], third_ratio=r["third_ratio"],
                              committed_ratio=c.get("sim_ratio", np.nan),
                              committed_third=c.get("third_ratio", np.nan),
                              matches_committed=bool(abs(r["ratio"] - c.get("sim_ratio", np.nan)) < 1e-6)))
            print(f"steps U={U} {level:9s} ratio={r['ratio']:.6f} third={r['third_ratio']:.6f} "
                  f"reads={n_reads} W={weight:.1f} Trows={n_T_rows} Tmol={n_T_mol}", flush=True)
    write_tsv(f"{OUTDIR}/r2_phr_ratio_steps.tsv",
              ["level", "extra_edits", "U", "n_reads", "effective_weight", "n_T_rows_model",
               "n_T_molecules_model", "T_weight_model", "ratio", "third_ratio",
               "committed_ratio", "committed_third", "matches_committed"], steps)

    # exposure decomposition: R_U x T_V
    decomp = []
    combo_levels = []
    # joint full 3x3
    combo_levels.append(("joint", tuple(range(4)), [(u, v) for u in (0, 1, 3) for v in (0, 1, 3)]))
    # per map selected combos
    for i, n in enumerate(NAMES):
        combo_levels.append((n, (i,), [(0, 0), (1, 1), (1, 0), (0, 1), (3, 3), (3, 0), (0, 3)]))
    for level, idxs, pairs in combo_levels:
        base_log = None
        for R_U, T_U in pairs:
            mlist = []
            for i in idxs:
                mR = maps[R_U][i]
                mT = maps[T_U][i]
                mlist.append(copy_map_with(maps[0][i], mR=mR, mT=mT))
            t1 = time.time()
            r = fit_ratio(mlist)
            lr = float(np.log(r["ratio"]))
            if (R_U, T_U) == (0, 0):
                base_log = lr
            decomp.append(dict(level=level, R_U=R_U, T_U=T_U, ratio=r["ratio"],
                               third_ratio=r["third_ratio"], log_ratio=lr,
                               delta_log_vs_R0T0=(lr - base_log if base_log is not None else np.nan),
                               fit_seconds=time.time() - t1))
            print(f"decomp {level:9s} R{R_U}T{T_U} ratio={r['ratio']:.4f} "
                  f"third={r['third_ratio']:.4f} ({time.time()-t1:.1f}s)", flush=True)
    write_tsv(f"{OUTDIR}/r2_phr_exposure_decomposition.tsv",
              ["level", "R_U", "T_U", "ratio", "third_ratio", "log_ratio",
               "delta_log_vs_R0T0", "fit_seconds"], decomp)
    print(f"wrote PHR ratio/decomposition tables in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
