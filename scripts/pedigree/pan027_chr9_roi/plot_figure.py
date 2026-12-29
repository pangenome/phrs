#!/usr/bin/env python3
"""
Figure: similarity of every chunk of the PAN027 chr9 ROI to the 8 parental haplotypes.

Input: the table produced by extract_similarity.py (one row per chunk, one
jaccard_similarity_to_<parent> column per parental haplotype).

Each sequence gets 8 stacked strips (one per parent) at its own row; colour is
-log10(1 - jaccard); the strip labels show the parent name and the mean similarity
of that sequence to it.

The number beside each parent name is computed per ROI bin (max over the fragments that
fall in that bin) and then averaged over the 12 bins:

  --missing zero (default)  bins with no comparison count as 0  -> coverage-weighted
                            identity: "how well does this parent explain the whole sequence"
  --missing skip            bins with no comparison are excluded -> identity where comparable;
                            the denominator then differs per parent, so values are not
                            directly comparable across parents

usage: python plot_figure.py TABLE OUT_PREFIX [--missing zero|skip]
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize

PARENTS = ['PAN010#1#chr9', 'PAN010#2#chr9', 'PAN011#1#chr9', 'PAN011#2#chr9',
           'PAN010#1#chr3', 'PAN010#2#chr3', 'PAN011#1#chr3', 'PAN011#2#chr3']
# colour used behind each parent's strip label (alphabetical, as in viz_optimized.py)
PALETTE = dict(zip(sorted(PARENTS),
                   ['#FFD700', '#FF8C00', '#003366', '#87CEEB',
                    '#2E8B57', '#8B008B', '#B22222', '#708090']))

# inverted viridis: yellow (relatively least similar) -> dark purple (relatively most similar)
CMAP = LinearSegmentedColormap.from_list(
    'sim', ['#fde725', '#7ad151', '#22a884', '#2a788e', '#414487', '#440154'])


def logv(x):
    """similarity -> -log10(1 - s), the quantity that is compared within a chunk"""
    return np.nan if pd.isna(x) else -np.log10(max(1e-4, 1.0 - float(x)))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    table, out = args[0], args[1]
    missing = 'skip' if '--missing' in sys.argv and 'skip' in sys.argv else 'zero'
    color = 'absolute' if '--color' in sys.argv and 'absolute' in sys.argv else 'relative'
    def num(flag, dflt):
        if flag in sys.argv:
            return float(sys.argv[sys.argv.index(flag) + 1])
        return dflt
    vmin, vmax = num('--vmin', 0.90), num('--vmax', 1.00)   # absolute colour range
    df = pd.read_csv(table, sep='\t')

    # chunk columns, and the strips of one sequence share a row
    bins = sorted(set(zip(df.chrom_start, df.chrom_end)))
    cols = {c: i for i, c in enumerate(bins)}

    seqs = sorted(df.sequence_name.unique())
    assemblies = [s for s in seqs if s.startswith('PAN027')]
    reads = [s for s in seqs if not s.startswith('PAN027')]
    start = {s: df.loc[df.sequence_name == s, 'chrom_start'].min() for s in reads}
    seqs = assemblies + sorted(reads, key=lambda s: start[s])

    nrow = len(seqs) * len(PARENTS)
    tile = 0.9 / len(PARENTS)
    fig, ax = plt.subplots(figsize=(16, max(7.0, len(seqs) * 1.62)))
    fig.subplots_adjust(left=0.26, right=0.72, top=0.93, bottom=0.06)

    means = {}
    tiles = {}
    for si, seq in enumerate(seqs):
        sub = df[df.sequence_name == seq]
        for pi, parent in enumerate(PARENTS):
            col = 'jaccard_similarity_to_' + parent
            if col not in sub:
                continue
            per_bin = {}
            for _, row in sub.iterrows():
                v = row[col]
                if pd.isna(v):
                    continue
                b = cols[(row.chrom_start, row.chrom_end)]
                per_bin[b] = max(per_bin.get(b, -1), float(v))
            tiles[(si, pi)] = per_bin
            if per_bin:
                vals = [per_bin.get(b, 0.0 if missing == 'zero' else None)
                        for b in range(len(bins))]
                vals = [v for v in vals if v is not None]
                means[(si, pi)] = (float(np.mean(vals)), len(per_bin))

    plotted = []
    for si in range(len(seqs)):
        for b in range(len(bins)):
            vals = {pi: tiles[(si, pi)][b] for pi in range(len(PARENTS))
                    if (si, pi) in tiles and b in tiles[(si, pi)]}
            plotted.extend(vals.values())
            if not vals:
                continue
            logs = {pi: logv(v) for pi, v in vals.items()}
            if color == 'absolute':
                lo, hi = logv(vmin), logv(vmax)
            else:
                lo, hi = min(logs.values()), max(logs.values())
            for pi, lg in logs.items():
                if hi - lo < 1e-9:
                    inten = 0.8
                else:
                    inten = 0.1 + 0.9 * (lg - lo) / (hi - lo)
                    inten = min(1.0, max(0.0, inten))
                ax.add_patch(plt.Rectangle((b, si - 0.5 + pi * tile), 1, tile,
                                           color=CMAP(inten), lw=0))

    for si, seq in enumerate(seqs):
        for pi, parent in enumerate(PARENTS):
            y = si - 0.5 + pi * tile + tile / 2
            txt = parent
            if (si, pi) in means:
                val, cov = means[(si, pi)]
                txt = f'{parent}  {val:.2f}  {cov}/{len(bins)}'
            ax.text(len(bins) + 0.06, y, txt, va='center', ha='left', fontsize=7.4,
                    family='monospace', clip_on=False,
                    bbox=dict(boxstyle='square,pad=0.15', facecolor=PALETTE[parent],
                              alpha=0.30, edgecolor='none'))
        ax.text(-0.02, si, seq, transform=ax.get_yaxis_transform(), ha='right',
                va='center', fontsize=9.5, family='monospace')

    ax.set_xlim(0, len(bins))
    ax.set_ylim(len(seqs) - 0.5, -0.5)
    ax.set_yticks([])
    ax.set_xticks(np.arange(len(bins)) + 0.5)
    ax.set_xticklabels([f'{b[0]:,}' for b in bins], rotation=45, ha='right', fontsize=9)
    ax.set_xlabel(f'Position on {df.chrom.iloc[0]}', fontsize=11)
    ax.set_ylabel('assemblies (top) then reads, ordered by position', fontsize=10,
                  labelpad=132)
    ax.grid(axis='x', alpha=0.3, lw=0.5)
    lab = 'mean Jaccard, uncovered bins counted as 0' if missing == 'zero' \
        else 'mean Jaccard over covered bins'
    ax.set_title('Similarity of every chunk to the 8 parental haplotypes \u2014 '
                 'chr9 ROI, 60,000 bp', fontsize=13, pad=10)

    sm = plt.cm.ScalarMappable(cmap=CMAP, norm=Normalize(vmin=0, vmax=1))
    cbar = fig.colorbar(sm, ax=ax, shrink=0.42, aspect=16, pad=0.34)
    if color == 'absolute':
        ends = (vmin, (vmin + vmax) / 2, vmax)
    else:
        ends = (float(min(plotted)), (float(min(plotted)) + float(max(plotted))) / 2,
                float(max(plotted)))
    cbar.set_ticks([0.05, 0.5, 0.95])
    cbar.set_ticklabels([f'{v:.2f}' for v in ends])
    if color == 'relative':
        cbar.ax.text(0.5, -0.075, 'relative to the 8 parents of the same chunk',
                     transform=cbar.ax.transAxes, ha='center', va='top',
                     fontsize=8, style='italic', color='#333333')

    for ext in ('pdf', 'png'):
        fig.savefig(f'{out}.{ext}', dpi=150, bbox_inches='tight')
    print(f'wrote {out}.pdf / {out}.png  ({len(seqs)} sequences x {len(PARENTS)} parents, '
          f'{len(bins)} chunks, missing={missing})')


if __name__ == '__main__':
    main()
