#!/usr/bin/env python3
"""Source Data for main Fig. 3 (fig:fig3): one sheet per panel, the values each generator draws.

usage (repo root): python3 submission/scripts/source_data/make_source_data_fig3.py
Fig3a: make_fig4a_human_scatter.R with DATA_DIR=data/final33 (HG002 Pore-C, 20 kb, inter-chromosomal PHR sequence pairs).
Fig3b: make_fig4b_porec_community.R with the final-set matrix, 754-seed partition and global test of submission/scripts/figures/README.md.
Fig3c: make_fig4c_mouse_zygotene.R (data/mouse_*_phr_20000bp_seqlevel.tsv); Fig3c holds the zygotene scatter, Fig3c_trajectory the per-stage rho.
out: submission/source_data/Source_Data_Fig3.xlsx
"""
import datetime, os, re, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

def log(m): print(f"[{datetime.datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}] {m}", flush=True)
def check(ok, m):
    if not ok: sys.exit(f"FAILED: {m}")
    log(f"ok: {m}")

OUT = "submission/source_data/Source_Data_Fig3.xlsx"
PORE = "data/final33/human_HG002_porec_20000bp_seqlevel.tsv"
MAT = "data/final33/hg002_porec_contact_matrix_20000bp.tsv"
COMMS = "paper_prep/_brainstorming/community_freq754/arm.communities.freq754.paper_names.tsv"
GLOBAL = "scripts/hic/bw_mantel_pairsets.tsv"
PERM = "scripts/hic/bw_community_permutation.tsv"
STAGES = ["leptotene", "zygotene", "pachytene", "diplotene"]
CONTACT = "contact (mean ICE-balanced contact per 20 kb bin pair)"
PLOTTED = "plotted y (contact, zero raised to floor; log10 axis)"

def scatter(path):
    """Pairs as the R generators keep them: inter-chromosomal, non-NA jaccard and contact; floor = min positive / 2."""
    d = pd.read_csv(path, sep="\t")
    log(f"read {path}: {len(d)} rows")
    intra = d.chr_a == d.chr_b; na = d.jaccard.isna() | d.hic_contact_norm.isna()
    log(f"dropped {int(intra.sum())} same-chromosome pairs, {int((na & ~intra).sum())} pairs with NA jaccard or contact")
    d = d[~intra & ~na].reset_index(drop=True)
    floor = d.hic_contact_norm[d.hic_contact_norm > 0].min() / 2
    y = np.maximum(d.hic_contact_norm, floor)
    slope, icpt = np.polyfit(d.jaccard, np.log10(y), 1)
    log(f"kept {len(d)} pairs, {int((d.hic_contact_norm == 0).sum())} with zero contact drawn at floor {floor:.6g}; fit log10(y) = {icpt:.6g} + {slope:.6g} x")
    t = pd.DataFrame({"PHR sequence A": d.seq_a, "arm A": d.arm_a, "PHR sequence B": d.seq_b, "arm B": d.arm_b,
                      "PHR sequence A length (bp)": d.size_a, "PHR sequence B length (bp)": d.size_b,
                      "Jaccard similarity (fraction, x axis)": d.jaccard,
                      "summed contact (ICE-balanced)": d.hic_contact_raw, "valid 20 kb bin pairs (count)": d.hic_bins,
                      CONTACT: d.hic_contact_norm, PLOTTED: y})
    trailer = [("n pairs", len(t)), ("Spearman rho (Jaccard vs contact)", spearmanr(t.iloc[:, 6], t[CONTACT])[0]),
               ("zero-contact floor (min positive contact / 2)", floor),
               ("fit line: log10(plotted y) = intercept + slope * Jaccard; intercept", icpt), ("fit line slope", slope)]
    return t, trailer

def verify(sheet, n, rho_ref, n_ref, label):
    s = pd.read_excel(OUT, sheet_name=sheet, nrows=n)
    rho = spearmanr(s["Jaccard similarity (fraction, x axis)"], s[CONTACT])[0]
    log(f"verify {label} from sheet {sheet}: n {len(s)} (stated {n_ref}), Spearman rho {rho:.6f} -> {rho:.3f} (stated {rho_ref:.3f})")
    check(len(s) == n_ref and round(rho, 3) == rho_ref, f"{label} n and rho match")
    return rho

log(f"inputs: {PORE}; {MAT}; {COMMS}; {GLOBAL}; data/mouse_<stage>_phr_20000bp_seqlevel.tsv for {STAGES}; out {OUT}")
a, a_tr = scatter(PORE)

# Fig3b: arm-haplotype matrix ordered as make_fig4b_porec_community.R draws it (rows top-to-bottom = columns left-to-right)
m = pd.read_csv(MAT, sep="\t", index_col=0)
log(f"read {MAT}: {m.shape[0]} x {m.shape[1]}")
check(list(m.index) == list(m.columns) and np.allclose(m.values, m.values.T, rtol=0, atol=1e-12) and not m.isna().any().any(), "matrix square, symmetric, no NA")
cm = pd.read_csv(COMMS, sep="\t"); cm["base"] = cm.arm.str.replace(r"arm$", "", regex=True)
log(f"read {COMMS}: {len(cm)} arms, {cm.community.nunique()} communities")
base = [re.sub(r"_(MATERNAL|PATERNAL|HAP1|HAP2)_", "_", x) for x in m.index]
comm = pd.Series(base).map(dict(zip(cm.base, cm.community)))
check(not comm.isna().any(), f"all {len(base)} arm-haplotypes map to a community")
hap = {"MATERNAL": 1, "PATERNAL": 2, "HAP1": 3, "HAP2": 4}
def key(i):
    h, b, c = m.index[i], base[i], comm[i]; ch = b.split("_")[0][3:]
    return (re.sub(r"[0-9].*$", "", c) + f"{int(re.sub(r'^[^0-9]*', '', c)):05d}", {"X": 23, "Y": 24}.get(ch) or int(ch),
            1 if h.endswith("_p") else 2, b, next((v for k, v in hap.items() if f"_{k}_" in h), 5), h)
o = sorted(range(len(base)), key=key)
arms = [m.index[i] for i in o]; ocomm = [comm[i] for i in o]
mo = m.loc[arms, arms]
blocks = []
for i, c in enumerate(ocomm):
    if blocks and blocks[-1][0] == c: blocks[-1][2] = i + 1
    else: blocks.append([c, i + 1, i + 1])
check(len(blocks) == len(set(ocomm)), f"{len(blocks)} contiguous community blocks, one per community")
pos = mo.values[mo.values > 0]; floor_b = np.quantile(pos, 0.05)
log(f"drawn order {arms[0]} ... {arms[-1]}; display floor for zero cells (5th percentile of positive values) {floor_b:.6g}, {int((mo.values == 0).sum())} zero cells")
iu = np.triu_indices(len(arms), 1); same = np.equal.outer(ocomm, ocomm)[iu]; v = mo.values[iu]
ochr = [base[i].split("_")[0] for i in o]; inter = ~np.equal.outer(ochr, ochr)[iu]
log(f"B/W uses pairs on different chromosomes: {int(inter.sum())} of {len(v)} pairs, {int((~inter).sum())} same-chromosome pairs dropped")
w, bt = v[same & inter], v[~same & inter]; bw = bt.mean() / w.mean(); pm = pd.read_csv(PERM, sep="\t").query("run == 'HG002_porec_20000'").iloc[0]
g = pd.read_csv(GLOBAL, sep="\t").query("run == 'HG002_porec_20000' and statistic == 'BW' and partition == 'freq754' and pairs == 'inter'").iloc[0]
log(f"B/W: within {len(w)} pairs mean {w.mean():.10g} (file {int(g.n_within)}, {g.within_mean:.10g}); between {len(bt)} pairs mean {bt.mean():.10g} (file {int(g.n_between)}, {g.between_mean:.10g})")
log(f"B/W recomputed {bw:.6f} -> {bw:.3f}; file {g.BW:.6f}; caption 0.093. permutation p {pm.p_BW:.3g} ({PERM})")
check(len(w) == g.n_within and len(bt) == g.n_between and np.isclose(bw, g.BW, rtol=1e-9) and round(bw, 3) == 0.093 and np.isclose(bw, pm.BW, rtol=1e-5) and pm.pairs == len(w) + len(bt), "Fig3b B/W matches scripts/hic/bw_mantel_pairsets.tsv, scripts/hic/bw_community_permutation.tsv and caption")
b_rows = [["arm-haplotype (rows top to bottom; columns left to right)", "arm-level community"] + arms]
b_rows += [[h, c] + list(mo.loc[h]) for h, c in zip(arms, ocomm)]
b_rows += [[], ["community", "first index (1-based, rows and columns)", "last index", "arm-haplotypes (count)", "members"]]
b_rows += [[c, s, e, e - s + 1, ";".join(arms[s - 1:e])] for c, s, e in blocks]
b_rows += [[], ["cell values: inter-chromosomal Pore-C contact at 20 kb, ICE-balanced, per region pair divided by summed region length, scaled to the largest value (fraction of maximum); color = log10(value), zero cells drawn at the floor below"],
           ["display floor for zero cells (5th percentile of positive values)", floor_b],
           ["within-community pairs on different chromosomes (count, upper triangle)", len(w)], ["within-community mean", w.mean()],
           ["between-community pairs on different chromosomes (count)", len(bt)], ["between-community mean", bt.mean()], ["B/W (between mean / within mean)", bw],
           ["one-sided permutation p of B/W (communities shuffled over the arms, community sizes fixed, 100,000 permutations)", float(pm.p_BW)]]

# Fig3c: zygotene scatter + per-stage trajectory
st = {s: scatter(f"data/mouse_{s}_phr_20000bp_seqlevel.tsv") for s in STAGES}
c, c_tr = st["zygotene"]
traj = pd.DataFrame({"meiotic prophase stage": STAGES, "PHR pairs (count)": [len(st[s][0]) for s in STAGES],
                     "Spearman rho (Jaccard vs contact, per PHR pair)": [st[s][1][1][1] for s in STAGES]})
log("trajectory: " + ", ".join(f"{r[0]} n {r[1]} rho {r[2]:.3f}" for r in traj.itertuples(index=False)))

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    for name, tt in [("Fig3a", (a, a_tr)), ("Fig3b", None), ("Fig3c", (c, c_tr))]:
        if tt is None: pd.DataFrame(b_rows).to_excel(xw, sheet_name=name, index=False, header=False); continue
        t, tr = tt
        t.to_excel(xw, sheet_name=name, index=False)
        pd.DataFrame(tr).to_excel(xw, sheet_name=name, index=False, header=False, startrow=len(t) + 2)
    traj.to_excel(xw, sheet_name="Fig3c_trajectory", index=False)
log(f"wrote {OUT}: Fig3a {len(a)} rows, Fig3b {len(arms)} x {len(arms)} matrix + {len(blocks)} community blocks, Fig3c {len(c)} rows, Fig3c_trajectory {len(traj)} rows")

verify("Fig3a", len(a), 0.376, 2830, "Fig. 3A HG002 Pore-C")
verify("Fig3c", len(c), 0.614, 1135, "Fig. 3C zygotene")
t2 = pd.read_excel(OUT, sheet_name="Fig3c_trajectory")
check([round(x, 3) for x in t2.iloc[:, 2]] == [0.419, 0.614, 0.576, 0.245], "trajectory rho 0.419/0.614/0.576/0.245")
b2 = pd.read_excel(OUT, sheet_name="Fig3b", header=None, nrows=len(arms) + 1)
mm = b2.iloc[1:, 2:].astype(float).values; cc = b2.iloc[1:, 1].tolist(); sm = np.equal.outer(cc, cc)[iu]
hb = [re.sub(r"_(MATERNAL|PATERNAL|HAP1|HAP2)_", "_", x).split("_")[0] for x in b2.iloc[1:, 0]]; ib = ~np.equal.outer(hb, hb)[iu]
bw2 = mm[iu][~sm & ib].mean() / mm[iu][sm & ib].mean()
log(f"verify Fig3b from sheet: B/W {bw2:.6f} -> {bw2:.3f} (caption 0.093), within {int((sm & ib).sum())} between {int((~sm & ib).sum())} pairs")
check(round(bw2, 3) == 0.093 and np.array_equal(mm, mo.values), "Fig3b sheet B/W and matrix values")
log("done")
