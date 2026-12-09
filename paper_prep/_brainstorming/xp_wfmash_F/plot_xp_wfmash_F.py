# Xp seed loss in wfmash (default -F 0.0002) and its fix (-F 0.01), from the paper PHR caller output
import gzip, csv, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
D = sys.argv[1]; ARR = sys.argv[2]  # dir with inputs; xp_tandem dir with xp.bins.tsv and xp.array61.tsv
EX = 'HG03139#2#JBIEBY010000005.1:6948-506947_chrX_parm'
C_DEF, C_F = '#f47230', '#257de0'; INK, MUTED = '#1f1f1f', '#6b6b6b'
def tsv(p): return list(csv.DictReader((gzip.open if p.endswith('.gz') else open)(p, 'rt'), delimiter='\t'))
def phr(rows):
    d = {}
    for r in rows: d[r['seq']] = max(d.get(r['seq'], 0), int(r['region_end']) - int(r['region_start']))
    return d
wins = {k: tsv(f'{D}/ex.{k}.win.tsv') for k in ('default', 'F001')}
pw = {k: [r for r in tsv(f'{D}/xp_{f}.pw.gz') if r['seq'] == EX] for k, f in (('default', 'w500all'), ('F001', 'w500xpF001'))}
calls = {k: phr(tsv(f'{D}/xp_{f}.calls.gz')) for k, f in (('default', 'w500all'), ('F001', 'w500xpF001'))}
seqs = {r['seq'] for f in ('w500all', 'w500xpF001') for r in tsv(f'{D}/xp_{f}.pw.gz')}
bins = [(int(r['bin_kb']), float(r['frac61'])) for r in tsv(f'{ARR}/xp.bins.tsv') if r['flank'] == EX]
arr = [l.split('\t') for l in open(f'{ARR}/xp.array61.tsv') if l.startswith(EX)][0]
print('example', EX, 'array kb', arr[1:], 'PHR default', calls['default'].get(EX), 'F001', calls['F001'].get(EX), file=sys.stderr)

plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED})
fig = plt.figure(figsize=(10, 4.6))
gs = fig.add_gridspec(3, 2, width_ratios=[2.2, 1], height_ratios=[0.5, 3, 0.9], hspace=0.25, wspace=0.28)
XMAX = 150
# A1: the repeat
a0 = fig.add_subplot(gs[0, 0])
a0.bar([b + 0.5 for b, _ in bins if b < XMAX], [1] * sum(b < XMAX for b, _ in bins), width=1, color=[(0.45, 0.45, 0.45, min(1, f * 1.5)) for b, f in bins if b < XMAX], linewidth=0)
a0.set_xlim(0, XMAX); a0.set_yticks([]); a0.tick_params(axis='x', length=0, labelbottom=False)
for s in a0.spines.values(): s.set_visible(False)
a0.set_title('A   One Xp flank (HG03139#2)', loc='left', fontsize=10, color=INK, pad=14)
a0.text(0, 1.08, f'61 bp DXYS20 tandem array, {arr[1]}-{arr[2]} kb (gray: fraction of each 1 kb bin)', transform=a0.transAxes, fontsize=8.5, color=MUTED)
# A2: partners per window
a1 = fig.add_subplot(gs[1, 0], sharex=a0)
a1.axvspan(int(arr[1]), int(arr[2]), color='#ececec', zorder=0)
for k, c, lab in (('default', C_DEF, 'wfmash default (-F 0.0002)'), ('F001', C_F, 'wfmash -F 0.01')):
    x = [int(r['window_kb']) + 2.5 for r in wins[k] if int(r['window_kb']) < XMAX]
    y = [int(r['X']) + int(r['Y']) for r in wins[k] if int(r['window_kb']) < XMAX]
    a1.plot(x, y, color=c, lw=2, marker='o', ms=4, label=lab)
a1.set_ylabel('X and Y p flanks aligned\n(>= 3 kb per 5 kb window)')
a1.set_ylim(0, 440); a1.grid(axis='y', color='#e6e6e6', lw=0.8); a1.set_axisbelow(True)
for s in ('top', 'right'): a1.spines[s].set_visible(False)
a1.legend(frameon=False, loc='lower right', fontsize=8.5)
plt.setp(a1.get_xticklabels(), visible=False)
# A3: PHR calls
a2 = fig.add_subplot(gs[2, 0], sharex=a0)
for i, (k, c, lab) in enumerate((('default', C_DEF, 'default'), ('F001', C_F, '-F 0.01'))):
    L = calls[k].get(EX, 0) / 1000
    a2.barh(1 - i, min(L, XMAX), left=0, height=0.55, color=c)
    fails = [int(r['dist_from_telomere']) / 1000 for r in pw[k] if r['passes_threshold'] == 'False' and int(r['dist_from_telomere']) < XMAX * 1000]
    a2.text(min(L, XMAX) - 1 if L > XMAX else L + 1.5, 1 - i, f'PHR {L:.0f} kb', va='center', ha='right' if L > XMAX else 'left', fontsize=8.5, color='white' if L > XMAX else INK)
a2.set_yticks([1, 0]); a2.set_yticklabels(['default', '-F 0.01']); a2.set_ylim(-0.6, 1.6)
a2.set_xlabel('distance from the Xp telomere (kb)')
for s in ('top', 'right', 'left'): a2.spines[s].set_visible(False)
a2.tick_params(axis='y', length=0)
# B: all X/Y p flanks
b = fig.add_subplot(gs[:, 1])
xy = sorted(s for s in seqs if s.endswith(('chrX_parm', 'chrY_parm')))
ch = [s for s in xy if calls['default'].get(s, 0) != calls['F001'].get(s, 0)]
for s in ch:
    y0, y1 = calls['default'].get(s, 0) / 1000, calls['F001'].get(s, 0) / 1000
    b.plot([0, 1], [y0, y1], color=C_F if y1 > y0 else C_DEF, lw=1.2, alpha=0.8, marker='o', ms=4)
up = sum(calls['F001'].get(s, 0) > calls['default'].get(s, 0) for s in ch)
b.set_xticks([0, 1]); b.set_xticklabels(['default', '-F 0.01']); b.set_xlim(-0.25, 1.25)
b.set_ylabel('PHR length (kb)'); b.set_ylim(0, 520)
for s in ('top', 'right'): b.spines[s].set_visible(False)
b.set_title('B   All X and Y p flanks', loc='left', fontsize=10, color=INK, pad=14)
b.text(0, 1.01, f'{len(ch)} of {len(xy)} change ({up} longer, {len(ch) - up} shorter), {len(xy) - len(ch)} identical', transform=b.transAxes, fontsize=8.5, color=MUTED)
fig.savefig(sys.argv[3] + '.pdf', bbox_inches='tight', pad_inches=0.25); fig.savefig(sys.argv[3] + '.png', dpi=200, bbox_inches='tight', pad_inches=0.25)
print('X/Y p flanks', len(xy), 'changed', len(ch), 'longer', up, file=sys.stderr)
