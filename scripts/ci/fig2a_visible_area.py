#!/usr/bin/env python3
"""Fig. 2a: how much of the drawing each community covers. We redraw the layout with make_fig2a_pggb_layout.R (same options as the published panel),
opaque colours, no anti-aliasing, no legend and no labels, and count the pixels of each community colour.
usage: fig2a_visible_area.py OUT.tsv   (from the repository root)"""
import re, subprocess, sys, tempfile, numpy as np
from pathlib import Path
from PIL import Image
src = Path("submission/scripts/figures/make_fig2a_pggb_layout.R").read_text()
def sub(rx, new, s):
    s, n = re.subn(rx, lambda m: new, s, flags=re.M)
    if n != 1: raise SystemExit(f"{n} matches of {rx}")
    return s
src = sub(r'^repo_root  <- .*', 'repo_root <- getwd()', sub(r'^point_alpha <- .*', 'point_alpha <- 1', sub(r'type = "cairo"\)', 'type = "cairo", antialias = "none")', src)))
i = src.index("# Surface the labelled communities"); src = src[:src.index("\n}\n", i) + 3] + "invisible(dev.off())\n"   # the legend and the labels come after the points
pal = dict(re.findall(r'\b(C\d+)="(#[0-9A-F]{6})"', src)); F = "data/fig2a_"
with tempfile.TemporaryDirectory() as t:
    Path(t, "d.R").write_text(src); subprocess.run(["Rscript", f"{t}/d.R", "--layout", F + "pggb_layout.final33.og.lay.tsv.gz", "--node-comm", F + "node_community.final33.freq754.tsv.gz", "--anchor-nodes", F + "anchor_nodes.final33.tsv", "--rotate", "332", "--out-dir", t, "--out-name", "f.png"], check=True, stdout=subprocess.DEVNULL)
    a = np.asarray(Image.open(f"{t}/f.png").convert("RGB")).astype(int)
k = a[..., 0] * 65536 + a[..., 1] * 256 + a[..., 2]; n = {c: int((k == int(h[1:], 16)).sum()) for c, h in pal.items()}; ink = int((k != 0xFFFFFF).sum())
if len(pal) != 15 or sum(n.values()) != ink: raise SystemExit(f"{len(pal)} colours, {sum(n.values())} of {ink} pixels")
with open(sys.argv[1], "w") as o:
    o.write("community\tpixels\tshare\n"); [o.write(f"{c}\t{n[c]}\t{n[c] / ink:.5f}\n") for c in sorted(n, key=lambda c: int(c[1:]))]; o.write(f"all\t{ink}\t1.00000\n")
