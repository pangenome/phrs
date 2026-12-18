#!/usr/bin/env python3
"""Source Data for main Fig. 1 (fig:fig1): one sheet per panel, the values each generator draws.

usage (repo root): python3 submission/scripts/source_data/make_source_data_fig1.py
Fig1a: submission/scripts/figures/make_fig1a_genomewide.R (its re-render is byte-identical to the submitted
       Fig1a_genomewide.png; the HPRCv2-repo script named in figures/README.md draws chr4/chr1/chr13 insets from an older table).
Fig1b: make_fig1b_lengths.R data/all-vs-all.1Mb.p95.id95.len.final33.tsv (final set).
out: submission/source_data/Source_Data_Fig1.xlsx
"""
import datetime, sys
import numpy as np, pandas as pd

def log(m): print(f"[{datetime.datetime.now().astimezone():%Y-%m-%d %H:%M:%S %Z}] {m}", flush=True)
def check(ok, m):
    if not ok: sys.exit(f"FAILED: {m}")
    log(f"ok: {m}")

OUT = "submission/source_data/Source_Data_Fig1.xlsx"
SURVEY = "data/hprc25272-wf.CHM13.100kb-xm5-id098-l10000-o3000.tsv.gz"
ANNOT, CYTO, PHRBED = "data/chm13-annotations.bed", "data/chm13v2.0_cytobands_allchrs.bed", "data/chm13.phrs.final.bed"
LENS = "data/all-vs-all.1Mb.p95.id95.len.final33.tsv"
CHROMS = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]
ALL = CHROMS + ["chrM"]  # partner columns the generator parses
log(f"inputs: {SURVEY}; {ANNOT}; {CYTO}; {PHRBED}; {LENS}; out {OUT}")

def write_blocks(writer, sheet, blocks):
    """Stack (title, DataFrame, index?) blocks in one sheet, a title row above each, one empty row between."""
    r, heads = 0, []
    for title, df, idx in blocks:
        pd.DataFrame([[title]]).to_excel(writer, sheet_name=sheet, startrow=r, header=False, index=False)
        df.to_excel(writer, sheet_name=sheet, startrow=r + 1, index=idx)
        heads.append(r + 1); r += len(df) + 3
    log(f"sheet {sheet}: {len(blocks)} blocks, {r - 2} rows, header rows (0-based) {heads}")
    return heads

# ---------------- Fig1a: main track ----------------
d = pd.read_csv(SURVEY, sep="\t", dtype={"chroms-num_haplotypes": str})
log(f"read {SURVEY}: {len(d)} windows")
d["chromosome"] = d.chrom.str.extract(r"^CHM13#0#(chr[0-9XYM]+)$", expand=False)
keep = d.chromosome.isin(CHROMS)
log(f"dropped {int((~keep).sum())} windows not on chr1-22, X, Y (generator filters chrM / unparsed names)")
d = d[keep].reset_index(drop=True)
ignored = 0
parts = []
for raw, self_chr in zip(d["chroms-num_haplotypes"], d.chromosome):
    cnt = {}
    if isinstance(raw, str) and raw != "":
        for pair in raw.split(","):
            p = pair.strip().split("-")
            if len(p) >= 2 and "-".join(p[:-1]) in ALL: cnt["-".join(p[:-1])] = int(p[-1])
            else: ignored += 1
    parts.append({c: v for c, v in cnt.items() if c != self_chr and v > 0})
log(f"partner entries ignored as the generator does (not chr1-22/X/Y/M, e.g. chrUn): {ignored}")
d["n_other"] = [len(p) for p in parts]
max_other = int(d.n_other.max())
if max_other <= 5: br, lab = list(range(max_other + 2)), [str(i) for i in range(max_other + 1)]
elif max_other < 11: br, lab = [0, 1, 2, 3, 4, 5, 10, max_other + 1], ["0", "1", "2", "3", "4", "5-9", f"10-{max_other}"]
else: br, lab = [0, 1, 2, 3, 4, 5, 10, 15, np.inf], ["0", "1", "2", "3", "4", "5-9", "10-14", "15+"]
# R cut(right = FALSE, include.lowest = TRUE): [b_i, b_i+1), last interval closed
bi = np.minimum(np.searchsorted(br, d.n_other, side="right") - 1, len(lab) - 1)
d["bin"] = [lab[i] for i in bi]
log(f"max other chromosomes {max_other}; legend bins {lab} on breaks {br} (left-closed)")
for l in lab:
    v = d.n_other[d.bin == l]
    log(f"  legend bin {l}: {len(v)} windows, other-chromosome counts {v.min() if len(v) else '-'}..{v.max() if len(v) else '-'}")
d["order"] = d.chromosome.map({c: i for i, c in enumerate(CHROMS)})
d["partners"] = [";".join(f"{c}:{p[c]}" for c in ALL if c in p) for p in parts]
d["p"] = parts
d = d.sort_values(["order", "start"], kind="mergesort").reset_index(drop=True)
main = pd.DataFrame({"chromosome (CHM13, top to bottom)": d.chromosome, "window start (bp, 0-based)": d.start,
                     "window end (bp)": d.end, "other chromosomes reached (count)": d.n_other,
                     "color bin as drawn (legend label)": d.bin,
                     "other chromosomes reached (chromosome:haplotypes, count)": d.partners})

# ---------------- Fig1a: region track ----------------
an = pd.read_csv(ANNOT, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chromosome", "start", "end", "name"])
log(f"read {ANNOT}: {len(an)} regions; dropped {int((an.name == 'PHR-sex').sum())} PHR-sex and {int((an.name == 'Centromere').sum())} Centromere rows (generator)")
an = an[~an.name.isin(["PHR-sex", "Centromere"])].copy()
an["name"] = an.name.replace({"PHR-acro": "Acrocentric PHR", "PAR1": "PAR", "PAR2": "PAR", "XTR1": "XTR", "XTR2": "XTR"})
cy = pd.read_csv(CYTO, sep="\t", header=None, names=["chromosome", "start", "end", "band", "stain"])
cen = cy[cy.stain == "acen"].groupby("chromosome", as_index=False).agg(start=("start", "min"), end=("end", "max")).assign(name="CEN")
check(len(cen) == 24, f"centromeres from cytoband acen bands: {len(cen)} chromosomes")
ph = pd.read_csv(PHRBED, sep="\t", header=None, names=["chromosome", "start", "end", "arm"]).assign(name="PHR")
check(len(ph) == 38, f"{PHRBED}: {len(ph)} CHM13 PHRs of this study")
reg = pd.concat([an, cen, ph[["chromosome", "start", "end", "name"]]], ignore_index=True)
n0 = len(reg); reg = reg[reg.chromosome.isin(CHROMS)].copy()
log(f"region track: {len(reg)} regions kept, {n0 - len(reg)} dropped (not on chr1-22, X, Y)")
pad = np.maximum(0, (2.0 - (reg.end - reg.start) / 1e6) / 2)
reg["xs"], reg["xe"] = np.maximum(0, reg.start / 1e6 - pad), reg.end / 1e6 + pad
reg["order"] = reg.chromosome.map({c: i for i, c in enumerate(CHROMS)})
reg = reg.sort_values(["order", "start", "name"], kind="mergesort")
region = pd.DataFrame({"chromosome": reg.chromosome, "region class (legend label)": reg.name,
                       "start (bp, 0-based)": reg.start, "end (bp)": reg.end,
                       "drawn start (Mbp; regions < 2 Mbp padded to 2 Mbp)": reg["xs"],
                       "drawn end (Mbp)": reg["xe"]}).reset_index(drop=True)

# ---------------- Fig1a: insets ----------------
d["start_mbp"], d["end_mbp"] = d.start / 1e6, d.end / 1e6
def inset(chrom, lo, hi):
    w = d[(d.chromosome == chrom) & (d.start_mbp >= lo) & (d.end_mbp <= hi)]
    rows = [c for c in ALL if c != chrom and sum(p.get(c, 0) for p in w.p) > 0]
    m = pd.DataFrame([[p.get(c, 0) for p in w.p] for c in rows], index=rows,
                     columns=[f"{s}-{e}" for s, e in zip(w.start, w.end)])
    sig = [j for j in range(m.shape[1]) if m.iloc[:, j].sum() > 0]
    m = m.iloc[:, :max(sig) + 1]  # generator trims trailing windows without signal
    log(f"inset {chrom} [{lo:.6f}, {hi:.6f}] Mbp: {len(w)} windows, {len(rows)} partner rows with signal, {len(w) - m.shape[1]} trailing empty windows trimmed")
    m.index.name = "partner chromosome (top to bottom) \\ window start-end (bp)"
    return m
e10, e5 = d.end_mbp[d.chromosome == "chr10"].max(), d.end_mbp[d.chromosome == "chr5"].max()
i10, i5, i21 = inset("chr10", e10 - 0.4, e10), inset("chr5", e5 - 0.4, e5), inset("chr21", 0, 5)

# ---------------- Fig1b ----------------
L = pd.read_csv(LENS, sep="\t", dtype=str)
log(f"read {LENS}: {len(L)} flanks")
L["arm_label"] = L.seq.str.extract(r".*_chr([0-9XYM]+)_([pq])arm.*").agg("".join, axis=1)
check(L.arm_label.notna().all(), "arm label parsed from every seq")
v = L[L.region_start != "."].copy()
log(f"kept {len(v)} PHRs; dropped {len(L) - len(v)} flanks without a PHR (region_start '.')")
v["len_kbp"] = (v.region_end.astype(int) - v.region_start.astype(int)) / 1000
check(v.len_kbp.between(0, 500).all(), "all PHR lengths within [0, 500] kbp")
bins = np.minimum((v.len_kbp // 10).astype(int), 49)  # [0,10) ... [490,500]; 500 goes to the last bin
chrom_lab = [c[3:] for c in CHROMS]
cols = [f"{a} arm {b}-{b + 10} kbp" for a in "pq" for b in range(0, 500, 10)]
M = pd.DataFrame(0, index=chrom_lab, columns=cols)
for (lab_, b), n in pd.Series(1, index=pd.MultiIndex.from_arrays([v.arm_label, bins])).groupby(level=[0, 1]).sum().items():
    M.loc[lab_[:-1], f"{lab_[-1]} arm {b * 10}-{b * 10 + 10} kbp"] = n
M["p arm PHRs (count)"] = M[cols[:50]].sum(axis=1); M["q arm PHRs (count)"] = M[cols[50:]].sum(axis=1)
M.index.name = "chromosome (top to bottom) \\ PHR length bin (PHRs, count)"

with pd.ExcelWriter(OUT, engine="openpyxl") as w:
    H = write_blocks(w, "Fig1a", [
        ("Fig. 1a main tracks: CHM13 100 kb windows, colored by the number of other chromosomes reached (legend bins as the generator labels them)", main, False),
        ("Fig. 1a region track (drawn under each chromosome)", region, False),
        ("Fig. 1a inset chr10 q-end: haplotypes reaching each partner chromosome (count)", i10, True),
        ("Fig. 1a inset chr5 q-end: haplotypes reaching each partner chromosome (count)", i5, True),
        ("Fig. 1a inset chr21 p-arm: haplotypes reaching each partner chromosome (count)", i21, True)])
    write_blocks(w, "Fig1b", [("Fig. 1b: PHRs per 10 kbp length bin, p-arm panel (left) and q-arm panel (right); last bin 490-500 kbp is drawn as 500+ and includes PHRs of exactly 500 kbp", M, True)])
log(f"wrote {OUT}")

# ---------------- verification, read back from the sheets ----------------
a = pd.read_excel(OUT, sheet_name="Fig1a", skiprows=H[0], nrows=len(main))
log(f"verify Fig1a: {len(a)} window rows read back")
pp = [dict((k, int(x)) for k, x in (t.split(":") for t in s.split(";"))) if isinstance(s, str) else {} for s in a.iloc[:, 5]]
clen = a.groupby(a.columns[0])[a.columns[2]].max()
ln = a.iloc[:, 0].map(clen)
short = (a.iloc[:, 2] - a.iloc[:, 1] < 10000) & a.iloc[:, 0].isin(["chr3", "chr19"])
shared = pd.Series([any(x >= 47 for x in p.values()) for p in pp])
endw = (a.iloc[:, 1] < 1e6) | (a.iloc[:, 2] > ln - 1e6)
q = ~short
log(f"verify Methods: windows {int(q.sum())} (stated 31,183) after leaving out {int(short.sum())} chr3/chr19 last windows < 10 kb; "
    f"within 1 Mb of an end {int((endw & q).sum())} (stated 502), {100 * (endw & q).sum() / q.sum():.1f}% (stated 1.6%); "
    f"shared (>= 47 haplotypes on another chromosome) {int((shared & q).sum())} (stated 808), at ends {int((shared & endw & q).sum())} (stated 120), "
    f"{100 * (shared & endw & q).sum() / (shared & q).sum():.1f}% (stated 14.9%)")
r = pd.read_excel(OUT, sheet_name="Fig1a", skiprows=H[1], nrows=len(region))
log(f"verify Fig1a region track: PHR {int((r.iloc[:, 1] == 'PHR').sum())} (generator stops unless 38), Acrocentric PHR {int((r.iloc[:, 1] == 'Acrocentric PHR').sum())} (generator log 59), CEN {int((r.iloc[:, 1] == 'CEN').sum())} (24)")
c5 = pd.read_excel(OUT, sheet_name="Fig1a", skiprows=H[3], nrows=len(i5), index_col=0).dropna(axis=1, how="all")
n13 = [int((c5[c] >= 100).sum()) for c in c5.columns[-2:]]
log(f"verify caption: chr5 q-end inset, partner chromosomes with >= 100 haplotypes in window {c5.columns[-2]}: {n13[0]}, in window {c5.columns[-1]}: {n13[1]} "
    f"(caption 13 in each of the last two windows); in both windows: {int((c5.iloc[:, -2:] >= 100).all(axis=1).sum())}")
free = {"chr2": "p", "chr3": "p", "chr5": "p", "chr8": "q", "chr11": "q", "chr14": "q", "chr18": "q"}
for c, s in free.items():
    sel = (a.iloc[:, 0] == c) & ((a.iloc[:, 1] < 500000) if s == "p" else (a.iloc[:, 2] > clen[c] - 500000))
    log(f"verify caption: {c}{s} terminal 500 kb, {int(sel.sum())} windows, max other chromosomes reached {int(a.iloc[:, 3][sel].max())} (caption: no partner, 0)")
b = pd.read_excel(OUT, sheet_name="Fig1b", skiprows=1, index_col=0)
tot = int(b.iloc[:, :100].values.sum())
arms = int((b["p arm PHRs (count)"] > 0).sum() + (b["q arm PHRs (count)"] > 0).sum())
zero = [f"{i}{s}" for s in "pq" for i in b.index if b.loc[i, f"{s} arm PHRs (count)"] == 0]
edge = int(b["p arm 490-500 kbp"].sum() + b["q arm 490-500 kbp"].sum())
log(f"verify Fig1b from sheet: PHRs {tot} (text 15,641); arms with PHRs {arms} (text 41); arms without: {', '.join(zero)} (text 2p, 3p, 5p, 8q, 11q, 14q, 18q); "
    f"last column 490-500 kbp {edge} (text: 1,110 PHRs reach 500 kbp; the column also holds 490-499.99 kbp)")
log(f"verify Fig1b from input: flanks {len(L)} (text 18,794); PHRs of exactly 500 kbp {int((v.len_kbp == 500).sum())} (text 1,110); "
    f"median {v.len_kbp.median():.1f} kbp (text 105), mean {v.len_kbp.mean():.1f} kbp (text 144)")
