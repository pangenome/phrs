#!/usr/bin/env python3
"""Response Figure 1 (letter, referee 3 point 6): X and Y p-arm flanks aligned in each 5 kb window of one Xp flank
(HG03139#2), with the default wfmash minimizer frequency filter (the submitted alignments, rerun in
flank5mb/xpF/paf_paper_check, 9,777 records) and with -F 0.01 (flank5mb/xpF/paf_F001, 11,351 records).
A flank counts in a window when one of its alignments overlaps the window on the target; the target flank itself is not counted.
usage: response_fig1_xp_filter.py DEFAULT.paf.gz F001.paf.gz ARRAY_START_KB ARRAY_END_KB PHR_END_DEFAULT_KB PHR_END_F001_KB OUT_PREFIX"""
import gzip, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
dflt, f001, a0, a1, e0, e1, out = sys.argv[1:8]
a0, a1, e0, e1 = map(float, (a0, a1, e0, e1))
W, L = 5000, 500000
def counts(path):
    win = [set() for _ in range(L // W)]; n = 0; self_hits = 0
    for line in gzip.open(path, "rt"):
        f = line.split("\t"); n += 1
        q, t, ts, te = f[0], f[5], int(f[7]), int(f[8])
        if q == t: self_hits += 1; continue
        if not (q.endswith("chrX_parm") or q.endswith("chrY_parm")): continue
        for w in range(ts // W, min((te - 1) // W, L // W - 1) + 1): win[w].add(q)
    print(f"{path}: {n} records, {self_hits} self, target {t}", flush=True)
    return [len(s) for s in win]
c0, c1 = counts(dflt), counts(f001)
inside = [i for i in range(len(c0)) if i * W >= a0 * 1000 and (i + 1) * W <= a1 * 1000]
print(f"windows fully inside the array {a0:g}-{a1:g} kb: {len(inside)}; default {min(c0[i] for i in inside)}-{max(c0[i] for i in inside)} flanks, "
      f"-F 0.01 {min(c1[i] for i in inside)}-{max(c1[i] for i in inside)} flanks")
with open(f"{out}.tsv", "w") as fo:
    fo.write("window_start_kb\tdefault_xy_p_flanks\tF001_xy_p_flanks\n")
    for i in range(len(c0)): fo.write(f"{i * W // 1000}\t{c0[i]}\t{c1[i]}\n")
x = [i * W / 1000 for i in range(len(c0) + 1)]  # last window drawn to 500 kb
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.axvspan(a0, a1, color="0.88", lw=0, label="DXYS20 array")
ax.step(x, c0 + c0[-1:], where="post", color="#D55E00", label=f"default filter (PHR ends at {e0:g} kb)")
ax.step(x, c1 + c1[-1:], where="post", color="#0072B2", label=f"-F 0.01 (PHR ends at {e1:g} kb)")
ax.set_xlim(0, 500); ax.set_ylim(0, None)
ax.set_xlabel("distance from the telomere in HG03139#2 Xp (kb)"); ax.set_ylabel("X and Y p flanks aligned\nper 5 kb window")
ax.legend(frameon=False, fontsize=8, loc="lower right"); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(f"{out}.pdf"); fig.savefig(f"{out}.png", dpi=200)
print(f"wrote {out}.pdf, {out}.png, {out}.tsv")
