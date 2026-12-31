#!/usr/bin/env python3
"""Shared helpers for the Lane B round-2 PHR selection-change analyses.

The four PHR contact maps come from certain/review/fin3/tab_genome/{porec,cifi,hg002hic,chm13}.npz
and are fitted with scripts/hic/contact_certain_ratio.py (Setting / fit). We reconstruct the
simulated-molecule identity of the `true` rows in tables/r2_phr_true_molecules.npz (see
r2_phr_true_molecules.py; columns 0..6 verified identical to the committed npz `true` arrays).
"""
import copy, csv, os, sys
import numpy as np

REPO = "/home/erikg/phrs"
sys.path.insert(0, f"{REPO}/scripts/hic")
import contact_certain_ratio as ccr

TAB_DIR = "/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33/certain/review/fin3/tab_genome"
COMM_TSV = f"{REPO}/data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"
TRID_NPZ = f"{REPO}/reconciliation/lanes/B/tables/r2_phr_true_molecules.npz"
OUTDIR = f"{REPO}/reconciliation/lanes/B/tables"
NAMES = ["porec", "cifi", "hg002hic", "chm13"]


def read_com():
    return {list(r.values())[0].replace("_parm", "_p").replace("_qarm", "_q"):
            list(r.values())[1] for r in ccr.rd(COMM_TSV)}


def load_maps(U, com=None):
    """Load the four maps with the published UNIQUE=U contact filter."""
    old = os.environ.get("UNIQUE")
    os.environ["UNIQUE"] = str(int(U))
    try:
        if com is None:
            com = read_com()
        maps = [ccr.Map(f"{TAB_DIR}/{n}.npz", com, "read") for n in NAMES]
    finally:
        if old is None:
            os.environ.pop("UNIQUE", None)
        else:
            os.environ["UNIQUE"] = old
    return maps


def fit_ratio(maps, start=None, **kw):
    """Fit the common top/third similarity class effects with the published distance classes."""
    s = ccr.Setting(maps, 3, 0)
    args = dict(kw)
    if start is not None:
        args["start"] = start
    r = s.fit([m.sim for m in maps], (2, 1), **args)
    b = r[0]
    out = dict(ratio=float(np.exp(b[0])), third_ratio=float(np.exp(b[1])), b=b,
               settings=s, converged=(r[2] if len(r) > 2 else True))
    if len(r) > 1:
        out["G"] = r[1]
    return out


def target_T_rows(m, T, trid, U):
    """For a Map loaded at UNIQUE=U from original true array T (rows match trid), return
    (k_model, trid_model, tp_model, tw_model, class_model) for the T rows entering the model."""
    nA = len(m.A)
    look = np.full(nA * nA, -1)
    look[m.ab[:, 0] * nA + m.ab[:, 1]] = np.arange(m.n)
    q = np.where(T[:, 0] >= 0, look[T[:, 0].astype(int)], -1)
    p = look[T[:, 3].astype(int)]
    k = (q >= 0) & (p >= 0) & (T[:, 6] >= U)
    assert int(k.sum()) == len(m.tq), (int(k.sum()), len(m.tq))
    return k, trid[k], m.tp, m.tw, m.sim[m.tp]


def copy_map_with(m_template, mR=None, mT=None):
    c = copy.copy(m_template)
    if mR is not None:
        for f in ("rq", "rk", "rx", "rid", "rw"):
            setattr(c, f, getattr(mR, f))
    if mT is not None:
        for f in ("tq", "tk1", "tx", "tp", "tk", "tw", "exact"):
            setattr(c, f, getattr(mT, f))
    return c


def molecule_groups(m):
    """Unique base read ids and contact-row indices per read for a Map's model contacts."""
    rid = m.rid.astype(np.int64)
    ur, inv = np.unique(rid, return_inverse=True)
    ridx = [np.nonzero(inv == j)[0] for j in range(len(ur))]
    w = np.array([m.rw[j].sum() for j in ridx])
    return ur, ridx, w


def sample_whole_molecules_count(rng, ur, ridx, n):
    pick = rng.choice(len(ur), n, replace=False)
    sel = np.concatenate([ridx[j] for j in pick]) if n > 0 else np.array([], int)
    sel.sort()
    return sel


def sample_whole_molecules_weight(rng, ur, ridx, w, target_w):
    order = rng.permutation(len(ur))
    cs = np.cumsum(w[order])
    idx = int(np.searchsorted(cs, target_w))
    cands = [j for j in (idx, idx + 1) if 1 <= j <= len(order)]
    k = min(cands, key=lambda j: abs(float(cs[j - 1]) - target_w))
    pick = order[:k]
    sel = np.concatenate([ridx[j] for j in pick])
    sel.sort()
    return sel


def sample_rows_weight(rng, vals, target_w):
    order = rng.permutation(len(vals))
    cs = np.cumsum(vals[order])
    idx = int(np.searchsorted(cs, target_w))
    cands = [j for j in (idx, idx + 1) if 1 <= j <= len(order)]
    k = min(cands, key=lambda j: abs(float(cs[j - 1]) - target_w))
    sel = order[:k]
    sel.sort()
    return sel
