#!/usr/bin/env python3
"""Stepwise reconciliation figures: human (flank -> clean -> filter, and PHR density ratio)
and mouse (four-stage masking, orientation diagnostics, matched-cell controls, diploid targets).

Data provenance: reconciliation/lanes/{A,B,C,D,E}/tables and data/audit_sources/contact3d/ratio.
Every number is printed in the report and traced in the lane tables.
Output: human_stepwise.{png,pdf}, mouse_stepwise.{png,pdf} in this directory.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

OUT = Path(__file__).resolve().parent
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                     "figure.dpi": 160})

# ---------------------------------------------------------------- human
# Lane A series_bridge_50kb_compact.tsv, armset 0 (all arms) and 3 (clean arms), 50 kb.
H_STEPS = [
    # label, CHM13 (rho, lo, hi), HG002 (rho, lo, hi)
    ("published\n50 kb bins", (0.5330, 0.3464, 0.6557), (0.5243, 0.3304, 0.6496)),
    ("exact\n100 kb",        (0.2016, 0.0524, 0.3315), (0.3415, 0.1530, 0.5098)),
    ("clean\narms",          (0.1005, -0.0514, 0.2472), (0.1599, -0.0291, 0.3346)),
    ("clean\nmargin≥3",      (0.1101, -0.0526, 0.2530), (0.1433, -0.0286, 0.3046)),
]
# Six-genome clean-arm mean balanced rho, margin>=3 (Lane A report_r2 §3.1; D r2_distance_interaction)
DIST = [("0–100", 0.176, 0.098), ("100–600", 0.199, 0.188), ("600–1000", 0.117, 0.125)]
# PHR four-map density ratio, extra edits>=3 (main.tsv), + nested uniqueness (more.tsv)
RATIO = {
    "all ends":  [(2.962, 1.651, 5.313), (1.758, 0.970, 3.189), (1.612, 0.377, 6.889)],
    "no acro-p": [(1.990, 1.050, 3.773), (1.223, 0.730, 2.049), (0.965, 0.226, 4.132)],
    "no acro-p, X/Y": [(1.512, 0.961, 2.377), (0.969, 0.672, 1.399), (0.665, 0.176, 2.509)],
}
SEL = ["joint\nextra edits≥3", "+ per-mate\nmargin≥1", "+ per-mate\nmargin≥3"]

fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.2))
# (a) flank Mantel ladder
x = np.arange(len(H_STEPS))
for dx, col, name in ((-0.12, "#1f77b4", "CHM13"), (0.12, "#d62728", "HG002")):
    v = [s[1] if dx < 0 else s[2] for s in H_STEPS]
    ax[0].errorbar(x + dx, [t[0] for t in v],
                   yerr=[[t[0] - t[1] for t in v], [t[2] - t[0] for t in v]],
                   fmt="o", color=col, label=name, capsize=3, ms=5)
ax[0].axhline(0, color="0.6", lw=0.8, ls=":")
ax[0].set_xticks(x); ax[0].set_xticklabels([s[0] for s in H_STEPS], fontsize=7)
ax[0].set_ylabel("Mantel ρ (flank contact vs PHR similarity)")
ax[0].set_title("a  Flank ladder (50 kb)"); ax[0].legend(fontsize=7, frameon=False)
# (b) distance profile
xd = np.arange(len(DIST))
ax[1].plot(xd, [d[1] for d in DIST], "o-", color="#2ca02c", label="all contacts")
ax[1].plot(xd, [d[2] for d in DIST], "s--", color="#9467bd", label="same direction, MAPQ≥1")
ax[1].set_xticks(xd); ax[1].set_xticklabels([d[0] + " kb" for d in DIST], fontsize=7)
ax[1].set_ylabel("six-genome mean balanced ρ (margin≥3)")
ax[1].set_title("b  Distance from PHR (no near peak)"); ax[1].legend(fontsize=7, frameon=False)
# (c) PHR ratio ladder
xs = np.arange(3)
for (k, v), col in zip(RATIO.items(), ("#1f77b4", "#2ca02c", "#d62728")):
    ax[2].errorbar(xs, [t[0] for t in v],
                   yerr=[[t[0] - t[1] for t in v], [t[2] - t[0] for t in v]],
                   fmt="o-", color=col, label=k, capsize=3, ms=5)
ax[2].axhline(1, color="0.6", lw=0.8, ls=":")
ax[2].set_yscale("log")
ax[2].set_xticks(xs); ax[2].set_xticklabels(SEL, fontsize=7)
ax[2].set_ylabel("density ratio, most-similar quarter / less-similar half")
ax[2].set_title("c  PHR density ratio ladder (4 maps)"); ax[2].legend(fontsize=7, frameon=False)
fig.tight_layout()
fig.savefig(OUT / "human_stepwise.png")
fig.savefig(OUT / "human_stepwise.pdf")
plt.close(fig)

# ---------------------------------------------------------------- mouse
STAGES = ["lepto", "zygo", "pachy", "diplo"]
UNMASKED = [0.3878, 0.5656, 0.6210, 0.3353]   # same 318 pairs, unmasked (Lane E r1)
MASKED = [0.8036, 0.8066, 0.7903, 0.8007]     # same 318 pairs, sat050 mask
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.2))
xm = np.arange(4)
ax[0].plot(xm, UNMASKED, "o-", color="#7f7f7f", label="unmasked (318 pairs)")
ax[0].plot(xm, MASKED, "s-", color="#d62728", label="satellite-masked (318 pairs)")
ax[0].set_xticks(xm); ax[0].set_xticklabels(STAGES, fontsize=7)
ax[0].set_ylabel("20 kb arm-level Mantel ρ")
ax[0].set_title("a  Four-stage mouse: masking"); ax[0].legend(fontsize=7, frameon=False)

# (b) orientation diagnostics (haploid remap of the mouse PHR set)
bars = [("both mates\nminor satellite", 80.44), ("opposite\nrepeat unit", 99.89)]
ax[1].bar([0, 1], [80.44, 99.89], color=["#ff7f0e", "#2ca02c"], width=0.55)
ax[1].set_xticks([0, 1]); ax[1].set_xticklabels([b[0] for b in bars], fontsize=7)
ax[1].set_ylabel("% of contacts")
ax[1].set_title("b  Orientation of haploid PHR contacts")
for i, v in enumerate([80.44, 99.89]):
    ax[1].text(i, min(v + 2, 103), f"{v:.1f}%", ha="center", fontsize=7)
ax[1].set_ylim(0, 112)

# (c) matched-cell controls at 20 kb (haploid contact_sat0.5)
ax[2].bar([0, 1, 2], [0.8792, 0.7150, 0.5720], color=["#d62728", "#7f7f7f", "#7f7f7f"], width=0.55)
ax[2].set_xticks([0, 1, 2])
ax[2].set_xticklabels(["real", "contact-free\nfar", "contact-free\nnear"], fontsize=7)
ax[2].set_ylabel("20 kb Mantel ρ, matched cells")
ax[2].set_title("c  Haploid matched cells (leptotene)")
for i, v in enumerate([0.8792, 0.7150, 0.5720]):
    ax[2].text(i, v + 0.02, f"{v:.2f}", ha="center", fontsize=7)
ax[2].set_ylim(0, 1.05)
fig.tight_layout()
fig.savefig(OUT / "mouse_stepwise.png")
fig.savefig(OUT / "mouse_stepwise.pdf")
plt.close(fig)
print("wrote human_stepwise.{png,pdf} mouse_stepwise.{png,pdf}")
