#!/usr/bin/env python3
"""Source Data for main Fig. 2 (fig:fig2): one sheet per panel, the values each generator draws.

usage (repo root): python3 submission/scripts/source_data/make_source_data_fig2.py
Fig2a: make_fig2a_pggb_layout.R --layout data/fig2a_pggb_layout.final33.og.lay.tsv.gz
       --node-comm data/fig2a_node_community.final33.freq754.tsv.gz --anchor-nodes data/fig2a_anchor_nodes.final33.tsv --rotate 332
Fig2b: make_fig2bc_jaccard_heatmaps.R data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv
       data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv (UPGMA = R hclust average, reimplemented below)
out: submission/source_data/Source_Data_Fig2.xlsx
"""
import datetime, math, sys
import numpy as np, pandas as pd

def log(m): print(f"[{datetime.datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}] {m}", flush=True)
def check(ok, m):
    if not ok: sys.exit(f"FAILED: {m}")
    log(f"ok: {m}")

OUT = "submission/source_data/Source_Data_Fig2.xlsx"
LAY, NC, ANC = ("data/fig2a_pggb_layout.final33.og.lay.tsv.gz", "data/fig2a_node_community.final33.freq754.tsv.gz",
                "data/fig2a_anchor_nodes.final33.tsv")
ROT = 332
DIST, LEID = "data/hprcv2.1Mb.subtelo.arm_dist_matrix.final33.tsv", "data/hprcv2.1Mb.subtelo.arm-leiden-k15.assignments.tsv"
PAL = dict(zip([f"C{i}" for i in range(1, 16)] + ["NA"],
               ["#2E6FBB", "#D95F02", "#1B9E77", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#17BECF",
                "#B2DF8A", "#FB9A99", "#FDBF6F", "#CAB2D6", "#6A3D9A", "#B15928", "#D9D9D9"]))
log(f"inputs: {LAY}; {NC}; {ANC}; rotation {ROT} degrees; {DIST}; {LEID}; out {OUT}")

def write_blocks(writer, sheet, blocks):
    """Stack (title, DataFrame, index?) blocks in one sheet, a title row above each, one empty row between."""
    r, heads = 0, []
    for title, df, idx in blocks:
        pd.DataFrame([[title]]).to_excel(writer, sheet_name=sheet, startrow=r, header=False, index=False)
        df.to_excel(writer, sheet_name=sheet, startrow=r + 1, index=idx)
        heads.append(r + 1); r += len(df) + 3
    log(f"sheet {sheet}: {len(blocks)} blocks, {r - 2} rows, header rows (0-based) {heads}")
    return heads

# ---------------- Fig2a ----------------
lay = pd.read_csv(LAY, sep="\t")
log(f"read {LAY}: {len(lay)} node-end rows (2 per graph node), {lay.component.nunique()} components")
main = int(lay.component.value_counts().idxmax())
n0 = len(lay); lay = lay[lay.component == main].reset_index(drop=True)
log(f"kept component {main} (most rows): {len(lay)} rows; dropped {n0 - len(lay)} rows of other components (not drawn)")
lay["node"] = lay.idx // 2 + 1
nc = pd.read_csv(NC, sep="\t", header=None, names=["node", "community"])
log(f"read {NC}: {len(nc)} nodes with a community")
check(nc.community.isin(PAL).all() and nc.node.is_unique, "node-community table: unique nodes, labels C1..C15")
lay["community"] = lay.node.map(dict(zip(nc.node, nc.community))).fillna("NA")
log(f"main-component rows without a community (drawn gray, 'no community'): {int((lay.community == 'NA').sum())}")
# draw order as the generator: NA first, then communities by ascending row count (stable)
size = lay.community.value_counts()
lay = lay.assign(_k1=lay.community != "NA", _k2=lay.community.map(size)).sort_values(["_k1", "_k2"], kind="mergesort").reset_index(drop=True)
px, py = lay.Y.to_numpy(float), lay.X.to_numpy(float)  # X/Y swapped
t = ROT * math.pi / 180; cx, cy = (px.min() + px.max()) / 2, (py.min() + py.max()) / 2
lay["x"] = cx + (px - cx) * math.cos(t) - (py - cy) * math.sin(t)
lay["y"] = cy + (px - cx) * math.sin(t) + (py - cy) * math.cos(t)
an = pd.read_csv(ANC, sep="\t", header=None, names=["community", "label", "node", "pref"])
lay["anchor"] = ""
anchors = []
for c, lab, node in zip(an.community, an.label, an.node):
    k = lay.index[lay.node == node]
    check(len(k) > 0, f"anchor node {node} ({lab}) in the main component")
    at = (lay.x[k].mean(), lay.y[k].mean())
    s = lay.index[lay.community == c]
    j = s[np.argmin((lay.x[s] - at[0]) ** 2 + (lay.y[s] - at[1]) ** 2)]
    lay.loc[j, "anchor"] = lab; anchors.append((c, lab, node, at, lay.node[j]))
    log(f"anchor {c} {lab}: node {node} at ({at[0]:.0f}, {at[1]:.0f}); black dot on node {lay.node[j]} ({lay.x[j]:.0f}, {lay.y[j]:.0f})")
lay["rank"] = lay.groupby("node", sort=False).ngroup() + 1
lay["end"] = lay.idx % 2 + 1
w = lay.pivot(index="node", columns="end", values=["x", "y"])
nd = lay.groupby("node").agg(community=("community", "first"), rank=("rank", "first"))
an_rows = lay[lay.anchor != ""]
nd["anchor"] = pd.Series([f"{v} (end {e})" for v, e in zip(an_rows.anchor, an_rows.end)], index=an_rows.node.to_numpy()).groupby(level=0).agg("; ".join)
nd["anchor"] = nd.anchor.fillna("")
check(w.notna().all().all() and len(w) * 2 == len(lay), f"{len(w)} nodes, each with both ends in the layout")
redraw = {"C11": "redrawn on top", "C2": "redrawn on top", "C15": "redrawn on top at 1.8x point size"}
fig2a = pd.DataFrame({"graph node id": w.index, "community (legend label)": nd.community.replace("NA", "no community").to_numpy(),
                      "color (hex; alpha 0.65)": nd.community.map(PAL).to_numpy(),
                      "x end 1 (odgi layout units, after X/Y swap and 332 deg rotation)": w[("x", 1)].to_numpy(),
                      "y end 1 (odgi layout units)": w[("y", 1)].to_numpy(),
                      "x end 2 (odgi layout units)": w[("x", 2)].to_numpy(), "y end 2 (odgi layout units)": w[("y", 2)].to_numpy(),
                      "drawing order (1 = drawn first)": nd["rank"].to_numpy(),
                      "redraw": nd.community.map(redraw).fillna("").to_numpy(),
                      "gene label anchored at this node (black dot)": nd.anchor.to_numpy()})

# ---------------- Fig2b ----------------
D0 = pd.read_csv(DIST, sep="\t", index_col=0)
check(list(D0.index) == list(D0.columns), f"{DIST}: {D0.shape[0]} x {D0.shape[1]}, same row and column order")
D = (D0.to_numpy() + D0.to_numpy().T) / 2
S = np.clip(1 - D, 0, 1)
arms = list(D0.index); n = len(arms)
L = pd.read_csv(LEID, sep="\t")
check(set(L.ChromArm) == set(arms), f"{LEID}: {len(L)} arms, same set as the matrix")
comm = dict(zip(L.ChromArm, L.Community))

def r_hclust_average(D):
    """R hclust(method = 'average') (Fortran hclust + hcass2): merge matrix, heights, leaf order."""
    d = D.copy(); n = len(d); flag = [True] * n; membr = [1.0] * n; INF = float("inf")
    nn, disnn = [0] * n, [INF] * n
    for i in range(n - 1):
        dmin = INF
        for j in range(i + 1, n):
            if d[i, j] < dmin: dmin, jm = d[i, j], j
        nn[i], disnn[i] = jm, dmin
    ia, ib, crit = [], [], []
    for _ in range(n - 1):
        dmin = INF
        for i in range(n - 1):
            if flag[i] and disnn[i] < dmin: dmin, im, jm = disnn[i], i, nn[i]
        i2, j2 = min(im, jm), max(im, jm)
        ia.append(i2); ib.append(j2); crit.append(dmin); flag[j2] = False
        dmin = INF
        for k in range(n):
            if flag[k] and k != i2:
                d[i2, k] = d[k, i2] = (membr[i2] * d[i2, k] + membr[j2] * d[j2, k]) / (membr[i2] + membr[j2])
                if i2 < k:
                    if d[i2, k] < dmin: dmin, jj = d[i2, k], k
                elif d[i2, k] < disnn[k]: disnn[k], nn[k] = d[i2, k], i2
        membr[i2] += membr[j2]; disnn[i2], nn[i2] = dmin, jj
        for i in range(n - 1):
            if flag[i] and nn[i] in (i2, j2):
                dmin = INF
                for j in range(i + 1, n):
                    if flag[j] and d[i, j] < dmin: dmin, jj = d[i, j], j
                nn[i], disnn[i] = jj, dmin
    iia, iib = [-(a + 1) for a in ia], [-(b + 1) for b in ib]  # negative = leaf (1-based)
    for i in range(n - 2):
        k = min(ia[i], ib[i])
        for j in range(i + 1, n - 1):
            if ia[j] == k: iia[j] = i + 1
            if ib[j] == k: iib[j] = i + 1
    for i in range(n - 1):
        if iia[i] > 0 and iib[i] < 0: iia[i], iib[i] = iib[i], iia[i]
        if iia[i] > 0 and iib[i] > 0: iia[i], iib[i] = min(iia[i], iib[i]), max(iia[i], iib[i])
    order = [iia[-1], iib[-1]]
    for i in range(n - 2, 0, -1):
        j = order.index(i); order[j:j + 1] = [iia[i - 1], iib[i - 1]]
    return list(zip(iia, iib)), crit, [-o - 1 for o in order]

merge, height, leaf = r_hclust_average(D)
tree = [arms[i] for i in leaf]
check(sorted(tree) == sorted(arms) and all(height[i] <= height[i + 1] for i in range(n - 2)), "UPGMA: all 41 leaves, monotone heights")
tpos = {a: i for i, a in enumerate(tree)}
levels = sorted(set(L.Community), key=lambda c: int(c[1:]))
corder = [a for c in levels for a in sorted([x for x in arms if comm[x] == c], key=lambda x: (tpos[x], x))]
lab = lambda a: a[3:].replace("_", "")
def members(m):
    return [arms[-m - 1]] if m < 0 else members(merge[m - 1][0]) + members(merge[m - 1][1])
idx = {a: i for i, a in enumerate(arms)}
def mat(order):
    m = pd.DataFrame(S[np.ix_([idx[a] for a in order], [idx[a] for a in order])], index=[lab(a) for a in order], columns=[lab(a) for a in order])
    m.index.name = "arm (rows top to bottom) \\ arm (columns left to right): Jaccard similarity (fraction)"
    return m
def annot(order):
    return pd.DataFrame({"position (top to bottom = left to right)": range(1, n + 1), "arm label": [lab(a) for a in order],
                         "arm side (label color: p red #CC3B38, q blue #1F5EA8)": [a[-1] for a in order],
                         "arm-level Leiden community": [comm[a] for a in order], "UPGMA leaf position": [tpos[a] + 1 for a in order]})
dend = pd.DataFrame({"merge step": range(1, n), "left (R hclust merge: -leaf or step)": [a for a, b in merge],
                     "right": [b for a, b in merge], "left members": [", ".join(lab(x) for x in members(a)) for a, b in merge],
                     "right members": [", ".join(lab(x) for x in members(b)) for a, b in merge],
                     "height (average-linkage Jaccard distance, 1 - similarity)": height})
bands, i = [], 0
while i < n:
    j = i
    while j + 1 < n and comm[corder[j + 1]] == comm[corder[i]]: j += 1
    bands.append((comm[corder[i]], i + 1, j + 1, j - i + 1, ", ".join(lab(a) for a in corder[i:j + 1]), PAL[comm[corder[i]]])); i = j + 1
bands = pd.DataFrame(bands, columns=["community", "first position", "last position", "arms (count)", "arms", "band color (hex)"])

with pd.ExcelWriter(OUT, engine="openpyxl") as wr:
    write_blocks(wr, "Fig2a", [(f"Fig. 2a: {len(fig2a)} graph nodes of the main component (component {main}); each node is drawn as two points, one per node end", fig2a, False)])
    H = write_blocks(wr, "Fig2b", [
        ("Fig. 2b left: arm-level Jaccard similarity, rows and columns in UPGMA (average-linkage) leaf order", mat(tree), True),
        ("Fig. 2b left: row/column annotation (tree order)", annot(tree), False),
        ("Fig. 2b left: UPGMA dendrogram drawn beside the rows (R hclust merge table)", dend, False),
        ("Fig. 2b right: the same matrix ordered by arm-level Leiden community, UPGMA position within community", mat(corder), True),
        ("Fig. 2b right: row/column annotation (community order)", annot(corder), False),
        ("Fig. 2b right: community color bands and outlined diagonal blocks", bands, False)])
    for ws in wr.sheets.values():  # cells without a value are not written
        for row in ws.iter_rows():
            for cell in row:
                if cell.value == "": cell.value = None
log(f"wrote {OUT}")

# ---------------- verification, read back from the sheets ----------------
a = pd.read_excel(OUT, sheet_name="Fig2a", skiprows=1)
cs = sorted(set(a.iloc[:, 1]) - {"no community"}, key=lambda c: int(c[1:]))
log(f"verify Fig2a from sheet: {len(a)} nodes, {2 * len(a)} drawn points (generator log: 729412 rows, component 7); "
    f"{len(cs)} communities colored (caption/legend 15): {', '.join(cs)}; no-community nodes {int((a.iloc[:, 1] == 'no community').sum())}; "
    f"rows {len(a) + 2} < Excel limit 1,048,576")
Rlog = {"C1": (119539, 173676), "C11": (105983, 209184), "C2": (161253, 158156), "C14": (41508, 124265), "C7": (162226, 205160), "C15": (72999, 116375)}
for c, labl, node, at, _ in anchors:
    r = a[a.iloc[:, 0] == node].iloc[0]
    m = ((r.iloc[3] + r.iloc[5]) / 2, (r.iloc[4] + r.iloc[6]) / 2)
    log(f"verify Fig2a anchor {labl}: node {node} mean of its two ends from sheet ({m[0]:.0f}, {m[1]:.0f}), generator log {Rlog[c]}")
    check((round(m[0]), round(m[1])) == Rlog[c], f"anchor {labl} position matches the generator log")
for h, nm in [(H[0], "tree"), (H[3], "community")]:
    m = pd.read_excel(OUT, sheet_name="Fig2b", skiprows=h, nrows=n, index_col=0).iloc[:, :n]
    log(f"verify Fig2b {nm} matrix from sheet: {m.shape[0]} x {m.shape[1]} (caption 41 x 41), symmetric {np.allclose(m.values, m.values.T)}, range {m.values.min():.4f}-{m.values.max():.4f}")
c = pd.read_excel(OUT, sheet_name="Fig2b", skiprows=H[5], nrows=len(bands)).iloc[:, :6]
log(f"verify Fig2b communities from sheet: {len(c)} bands (caption 15), arms {int(c.iloc[:, 3].sum())} (41); "
    f"C3 = {c.iloc[2, 4]} (CLAUDE.md: 3q 11p 15q 19p), C8 = {c.iloc[7, 4]} (7p 9q 16q)")
dd = pd.read_excel(OUT, sheet_name="Fig2b", skiprows=H[2], nrows=n - 1).iloc[:, :6]
def cut(k):
    lab_of = {x: x for x in arms}; grp = {x: {x} for x in arms}
    for a_, b_ in zip(dd.iloc[: n - k, 3], dd.iloc[: n - k, 4]):
        s = {f"chr{x[:-1]}_{x[-1]}" for x in (a_ + ", " + b_).split(", ")}
        for x in s: grp[x] = s
    return {frozenset(s) for s in grp.values()}
lc = {frozenset(x for x in arms if comm[x] == cc) for cc in levels}
for k in (14, 15):
    log(f"verify text: UPGMA cut into {k} clusters, Leiden communities with an identical UPGMA cluster: {len(lc & cut(k))} of {len(lc)} (text: 12 of 15)")
