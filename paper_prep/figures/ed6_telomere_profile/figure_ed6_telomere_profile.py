#!/usr/bin/env python3
"""Extended Data Fig. 6 - paralogous/allelic divergence ratio of each chromosome arm within and beyond 10 kb of the telomere, by community.

One line per arm joins its ratio within 10 kb (open circle) to its ratio beyond 10 kb (filled circle). Arms of the
communities not drawn apart, and arms without a community, are pooled as "other".
Input (see sources.tsv): data/audit_sources/terra/telomere_profile_arms.tsv (scripts/ci/telomere_profile_arms.py), env ED6_TSV.
Run from this directory: python3 figure_ed6_telomere_profile.py
"""
import csv, os, sys
import matplotlib; matplotlib.use("Agg")
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, NullFormatter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "../../../submission/scripts/figures"))
import fig_style as FS
FS.setup()
T = os.environ.get("ED6_TSV", os.path.join(HERE, "../../../data/audit_sources/terra/telomere_profile_arms.tsv"))
# canonical paper community palette (submission/scripts/figures/make_fig2a_pggb_layout.R)
TIERS = {"C7": "#E6AB02", "C15": "#B15928", "C14": "#6A3D9A", "C1": "#2E6FBB", "C11": "#FB9A99", "C3": "#1B9E77", "C8": "#A6761D"}
rows = [r for r in csv.DictReader(open(T), delimiter="\t") if "NA" not in (r["ratio_0-10kb"], r["ratio_10-500kb"])]
groups = list(TIERS) + ["other"]; DX = 0.22
cv = FS.Canvas(230.0, 114.0); ax = cv.ax(34.0, 6.0, 190.0, 84.0)
for r in rows:
    g = r["community"] if r["community"] in TIERS else "other"; x = groups.index(g); col = TIERS.get(g, "#777777")
    y = (float(r["ratio_0-10kb"]), float(r["ratio_10-500kb"]))
    ax.plot((x - DX, x + DX), y, color=col, lw=0.6, alpha=0.8, zorder=2)
    ax.plot(x - DX, y[0], "o", ms=2.6, mfc="white", mec=col, mew=0.6, zorder=3); ax.plot(x + DX, y[1], "o", ms=2.6, mfc=col, mec=col, mew=0.6, zorder=3)
ax.axhline(1, color="k", ls=":", lw=0.8, zorder=1)
ax.set_yscale("log"); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}")); ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_xlim(-0.6, len(groups) - 0.4); ax.set_xticks(range(len(groups))); ax.set_xticklabels(groups); ax.tick_params(axis="x", length=0)
ax.set_ylabel("paralogous / allelic ratio")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=2.6, mfc="white", mec="#555555", mew=0.6, label="within 10 kb of the telomere"),
                   Line2D([], [], marker="o", ls="", ms=2.6, mfc="#555555", mec="#555555", mew=0.6, label="beyond 10 kb")],
          loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False, handletextpad=0.2, columnspacing=1.5)
cv.save("figure_ed6_telomere_profile")
print(f"arms drawn {len(rows)}: " + ", ".join(f"{g} {sum((r['community'] if r['community'] in TIERS else 'other') == g for r in rows)}" for g in groups))
