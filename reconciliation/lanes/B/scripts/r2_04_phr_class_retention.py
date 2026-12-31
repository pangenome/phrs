#!/usr/bin/env python3
"""Lane B round 2, part 4: similarity-class retention of real and simulated PHR molecules under
the UNIQUE=1/3 selection, compared with whole-molecule thinning and monomer-pair-independent
thinning at matched retained counts.

Classes are the placed arm-pair similarity classes used by the PHR model (0 = lower half,
1 = third quarter, 2 = most similar quarter). Real contacts are weighted by their read weight
1/monomer_pairs; simulated contacts are weighted by the model exposure tw = PHR size product.
Nulls are 2000 draws; whole-molecule nulls sample reads (real) / simulated molecules (T), and
the monomer-pair-independent nulls sample individual contact rows uniformly.

Output: tables/r2_phr_class_retention.tsv (per map and pooled joint, real and simulated side).
"""
import csv, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r2_phr_lib import (NAMES, OUTDIR, TAB_DIR, TRID_NPZ, load_maps, target_T_rows)

SEED = 20270701
NREP = 2000


def mol_class_weights(m, trid_mod=None, tw=None, is_sim=False):
    """Return (u, M): unique molecule ids and (n_molecules, 3) sum of weights by similarity class."""
    if is_sim:
        ids = trid_mod.astype(np.int64)
        cls = m.sim[m.tp]
        w = tw
    else:
        ids = m.rid.astype(np.int64)
        cls = m.sim[m.rq]
        w = m.rw
    u, inv = np.unique(ids, return_inverse=True)
    M = np.zeros((len(u), 3), float)
    np.add.at(M, (inv, cls), w)
    return u, M


def write_tsv(path, hdr, rows):
    with open(path, "w") as f:
        w = csv.DictWriter(f, fieldnames=hdr, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{r[k]:.6g}" if isinstance(r.get(k), float) and np.isfinite(r[k])
                            else ("nan" if isinstance(r.get(k), float) else r.get(k)))
                        for k in hdr})


def ratio_top_low(ret):
    return float(ret[2] / ret[0]) if ret[0] > 0 else np.nan


def summarize_side(U, side, base_list, target_list, joint):
    nrep = NREP
    if joint:
        rng = np.random.default_rng(SEED + U * 100 + (0 if side == "real" else 1) + 50)
        base_cls = np.zeros(3)
        for tg in target_list:
            base_cls += (tg["Pr_base"] if side == "real" else tg["Pt_base"])
        null = np.empty(nrep)
        mono = np.empty(nrep)
        for rep in range(nrep):
            wsum = np.zeros(3)
            msum = np.zeros(3)
            for i, b in enumerate(base_list):
                tg = target_list[i]
                if side == "real":
                    M, row_w = b["Mr"], b["row_w_r_base"]
                    n_take, rows_take = tg["n_r_target"], tg["rows_r_target"]
                else:
                    M, row_w = b["Mt"], b["row_w_t_base"]
                    n_take, rows_take = tg["n_t_target"], tg["rows_t_target"]
                pick = rng.choice(len(M), n_take, replace=False)
                wsum += M[pick].sum(0)
                rpick = rng.choice(len(row_w), rows_take, replace=False)
                msum += row_w[rpick].sum(0)
            r = np.divide(wsum, base_cls, out=np.zeros(3), where=base_cls > 0)
            null[rep] = ratio_top_low(r)
            rm = np.divide(msum, base_cls, out=np.zeros(3), where=base_cls > 0)
            mono[rep] = ratio_top_low(rm)
        act_cls = np.zeros(3)
        for tg in target_list:
            act_cls += (tg["Pr"] if side == "real" else tg["Pt"])
        ret = np.divide(act_cls, base_cls, out=np.zeros(3), where=base_cls > 0)
        bm = sum(len(b["ur"] if side == "real" else b["ut"]) for b in base_list)
        tm = sum(tg["n_r_target"] if side == "real" else tg["n_t_target"] for tg in target_list)
        br = sum(b["rows_r"] if side == "real" else b["rows_t"] for b in base_list)
        tr = sum(tg["rows_r_target"] if side == "real" else tg["rows_t_target"] for tg in target_list)
        return [dict(base_cls=base_cls, act_cls=act_cls, ret=ret, null=null, mono=mono,
                     base_molecules=bm, target_molecules=tm, base_rows=br, target_rows=tr,
                     base_weight=float(base_cls.sum()), actual_weight=float(act_cls.sum()))]
    out = []
    for i, b in enumerate(base_list):
        tg = target_list[i]
        rng = np.random.default_rng(SEED + U * 100 + (0 if side == "real" else 1) + i)
        if side == "real":
            M, row_w = b["Mr"], b["row_w_r_base"]
            n_take, rows_take = tg["n_r_target"], tg["rows_r_target"]
            base_cls, act_cls = tg["Pr_base"], tg["Pr"]
            bm, tm = len(b["ur"]), tg["n_r_target"]
            brw, trw = b["rows_r"], tg["rows_r_target"]
        else:
            M, row_w = b["Mt"], b["row_w_t_base"]
            n_take, rows_take = tg["n_t_target"], tg["rows_t_target"]
            base_cls, act_cls = tg["Pt_base"], tg["Pt"]
            bm, tm = len(b["ut"]), tg["n_t_target"]
            brw, trw = b["rows_t"], tg["rows_t_target"]
        null = np.empty(nrep)
        mono = np.empty(nrep)
        for rep in range(nrep):
            pick = rng.choice(len(M), n_take, replace=False)
            w = M[pick].sum(0)
            r = np.divide(w, base_cls, out=np.zeros(3), where=base_cls > 0)
            null[rep] = ratio_top_low(r)
            rpick = rng.choice(len(row_w), rows_take, replace=False)
            wm = row_w[rpick].sum(0)
            rm = np.divide(wm, base_cls, out=np.zeros(3), where=base_cls > 0)
            mono[rep] = ratio_top_low(rm)
        ret = np.divide(act_cls, base_cls, out=np.zeros(3), where=base_cls > 0)
        out.append(dict(base_cls=base_cls, act_cls=act_cls, ret=ret, null=null, mono=mono,
                        base_molecules=bm, target_molecules=tm, base_rows=brw, target_rows=trw,
                        base_weight=float(base_cls.sum()), actual_weight=float(act_cls.sum())))
    return out


def self_row(U, side, mapname, r):
    ret = r["ret"]
    null = r["null"][np.isfinite(r["null"])]
    mono = r["mono"][np.isfinite(r["mono"])]
    act = float(ratio_top_low(ret))
    base_toplow = float(r["base_cls"][2] / r["base_cls"][0]) if r["base_cls"][0] > 0 else np.nan
    return dict(
        map=mapname, U=U, side=side,
        base_molecules=int(r["base_molecules"]), target_molecules=int(r["target_molecules"]),
        base_rows=int(r["base_rows"]), target_rows=int(r["target_rows"]),
        base_weight=float(r["base_weight"]), actual_weight=float(r["actual_weight"]),
        weight_retention=(float(r["actual_weight"] / r["base_weight"]) if r["base_weight"] > 0 else np.nan),
        base_toplow_ratio=base_toplow,
        w_low_base=float(r["base_cls"][0]), w_third_base=float(r["base_cls"][1]),
        w_top_base=float(r["base_cls"][2]),
        w_low_actual=float(r["act_cls"][0]), w_third_actual=float(r["act_cls"][1]),
        w_top_actual=float(r["act_cls"][2]),
        ret_low=float(ret[0]), ret_third=float(ret[1]), ret_top=float(ret[2]),
        toplow_retention_actual=act,
        null_nrep=int(null.size),
        null_toplow_mean=float(null.mean()) if null.size else np.nan,
        null_toplow_sd=float(null.std(ddof=1)) if null.size > 1 else np.nan,
        null_toplow_q025=float(np.percentile(null, 2.5)) if null.size else np.nan,
        null_toplow_q975=float(np.percentile(null, 97.5)) if null.size else np.nan,
        frac_null_toplow_ge_actual=(float(np.mean(null >= act)) if null.size and np.isfinite(act) else np.nan),
        mono_null_nrep=int(mono.size),
        mono_toplow_mean=float(mono.mean()) if mono.size else np.nan,
        mono_toplow_sd=float(mono.std(ddof=1)) if mono.size > 1 else np.nan,
        mono_toplow_q025=float(np.percentile(mono, 2.5)) if mono.size else np.nan,
        mono_toplow_q975=float(np.percentile(mono, 97.5)) if mono.size else np.nan)


def main():
    m0 = load_maps(0)
    trid_npz = np.load(TRID_NPZ)
    Tarr = {n: np.load(f"{TAB_DIR}/{n}.npz")["true"] for n in NAMES}
    trids = {n: trid_npz[f"trid_{n}"] for n in NAMES}
    base = []
    for i, m in enumerate(m0):
        n = m.name
        ur, Mr = mol_class_weights(m, is_sim=False)
        k0, trm, tpm, twm, clsm = target_T_rows(m, Tarr[n], trids[n], 0)
        ut, Mt = mol_class_weights(m, trid_mod=trm, tw=twm, is_sim=True)
        R = np.zeros((len(m.rq), 3))
        R[np.arange(len(m.rq)), m.sim[m.rq]] = m.rw
        T = np.zeros((len(m.tq), 3))
        T[np.arange(len(m.tq)), clsm] = twm
        base.append(dict(map=n, m=m, ur=ur, Mr=Mr, ut=ut, Mt=Mt,
                         rows_r=len(m.rq), rows_t=len(m.tq),
                         W_r=float(m.rw.sum()), W_t=float(m.tw.sum()),
                         row_w_r_base=R, row_w_t_base=T))
    rows = []
    for U in (1, 3):
        mt = load_maps(U)
        tlist = []
        for i, m in enumerate(mt):
            n = m.name
            b = base[i]
            ur_t, Mrs = mol_class_weights(m, is_sim=False)
            kU, trU, tpU, twU, clsU = target_T_rows(m, Tarr[n], trids[n], U)
            ut_t, Mts = mol_class_weights(m, trid_mod=trU, tw=twU, is_sim=True)
            tlist.append(dict(
                n_r_target=len(ur_t), n_t_target=len(ut_t),
                rows_r_target=len(m.rq), rows_t_target=len(m.tq),
                Pr=Mrs.sum(0), Pt=Mts.sum(0),
                Pr_base=b["Mr"].sum(0), Pt_base=b["Mt"].sum(0)))
        for side in ("real", "simulated"):
            res = summarize_side(U, side, base, tlist, joint=False)
            for i, r in enumerate(res):
                rows.append(self_row(U, side, base[i]["map"], r))
            rj = summarize_side(U, side, base, tlist, joint=True)[0]
            rows.append(self_row(U, side, "joint", rj))
        print(f"# U={U} done", flush=True)
    hdr = ["map", "U", "side", "base_molecules", "target_molecules", "base_rows", "target_rows",
           "base_weight", "actual_weight", "weight_retention", "base_toplow_ratio",
           "w_low_base", "w_third_base", "w_top_base", "w_low_actual", "w_third_actual",
           "w_top_actual", "ret_low", "ret_third", "ret_top", "toplow_retention_actual",
           "null_nrep", "null_toplow_mean", "null_toplow_sd", "null_toplow_q025",
           "null_toplow_q975", "frac_null_toplow_ge_actual", "mono_null_nrep",
           "mono_toplow_mean", "mono_toplow_sd", "mono_toplow_q025", "mono_toplow_q975"]
    write_tsv(f"{OUTDIR}/r2_phr_class_retention.tsv", hdr, rows)
    print("wrote r2_phr_class_retention.tsv")


if __name__ == "__main__":
    main()
