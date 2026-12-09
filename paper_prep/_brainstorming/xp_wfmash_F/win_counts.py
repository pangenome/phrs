# per 5 kb window of the target flank: distinct X-p and Y-p query flanks with >= 3 kb of aligned target bases in the window (self excluded)
import gzip, sys, collections
paf, out = sys.argv[1], sys.argv[2]
cov = collections.defaultdict(lambda: collections.defaultdict(int))  # (window) -> query -> bp
tname = None
for line in gzip.open(paf, 'rt'):
    f = line.split('\t'); q, t, ts, te = f[0], f[5], int(f[7]), int(f[8])
    if q == t: continue
    tname = t
    for w in range(ts // 5000 * 5000, te, 5000):
        cov[w][q] += min(te, w + 5000) - max(ts, w)
with open(out, 'w') as o:
    o.write('window_kb\tX\tY\n')
    for w in range(0, 500000, 5000):
        qs = [q for q, bp in cov[w].items() if bp >= 3000]
        o.write(f"{w//1000}\t{sum(q.endswith('chrX_parm') for q in qs)}\t{sum(q.endswith('chrY_parm') for q in qs)}\n")
print(paf, 'target', tname, file=sys.stderr)
