#!/usr/bin/env python3
"""Long-read DeepVariant (Parabricks, all-to-all on SM.dip.fa) support for every v1.3.2 edit of one haplotype.
usage: edit_longdv.py HAP BCFTOOLS OUT   in: v132_work/short/HAP.edits.vcf.gz, v132_work/mapq/HAP.tsv, longdv/SM.{hifi_blood,ont_duplex}.pb.vcf.gz
Per technology: agree = PASS 1/1 GQ>=20 with the same REF/ALT at the same POS; weak = a PASS call within +-10 bp carrying the same length change (any GT, any GQ);
opposite = a PASS call within +-10 bp with another length change; ref = RefCall GQ>=20 at the same POS; none = no record. First match in this order. dup = MAPQ>=20 bases < 90% of all (edit_mapq.sh)."""
import sys, subprocess, collections, datetime
H, B, O = sys.argv[1:4]; SM = H.split('#')[0]
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {H} {m}", file=sys.stderr, flush=True)
def q(vcf, reg=None):
    r = collections.defaultdict(list)
    for l in subprocess.run([B, 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT\t%GQ]\n'] + (['-r', reg] if reg else []) + [vcf], capture_output=True, text=True, check=True).stdout.splitlines():
        c, p, rf, a, f, gt, gq = (l.split('\t') + ['.', '.'])[:7]; r[c].append((int(p), rf, a, f, gt.replace('|', '/'), int(gq) if gq != '.' else 0))
    return r
E = q(f'v132_work/short/{H}.edits.vcf.gz'); src = {}
for l in subprocess.run(['zcat', f'v132_work/short/{H}.edits.vcf.gz'], capture_output=True, text=True, check=True).stdout.splitlines():
    if not l.startswith('#'): x = l.split('\t'); src[(x[0], int(x[1]))] = x[7].split('SRC=')[1]
dup = {}
for l in open(f'v132_work/mapq/{H}.tsv'):
    c, s, e, so, a, q20 = l.rstrip('\n').split('\t'); dup[(c, int(s))] = int(q20) < 0.9 * int(a)
n = sum(len(v) for v in E.values()); log(f"{n} edits, {len(src)} with SRC, {len(dup)} with MAPQ, {sum(dup.values())} dup")
if not n == len(src) == len(dup): sys.exit(f"ERROR count mismatch {n} {len(src)} {len(dup)}")
T = {}
for t in ('hifi_blood', 'ont_duplex'):
    T[t] = {c: v for c, v in q(f'longdv/{SM}.{t}.pb.vcf.gz').items() if c.startswith(H + '#')}; m = sum(len(v) for v in T[t].values()); log(f"{t}: {m} records on {H}")
    if m == 0: sys.exit(f"ERROR no {t} records on {H}")
import bisect
idx = {t: {c: [x[0] for x in v] for c, v in T[t].items()} for t in T}
def call(t, c, p, rf, a):
    v = T[t].get(c, []); i = bisect.bisect_left(idx[t].get(c, []), p - 10); d = len(a) - len(rf); got = set()
    while i < len(v) and v[i][0] <= p + 10:
        pp, r2, a2, f, gt, gq = v[i]; i += 1; ds = [len(x) - len(r2) for x in a2.split(',')]
        if f == 'PASS' and gt == '1/1' and gq >= 20 and pp == p and (r2, a2) == (rf, a): got.add('agree')
        elif f == 'PASS' and d in ds and '1' in gt.replace('2', '1'): got.add('weak')
        elif f == 'PASS': got.add('opposite')
        elif pp == p and f == 'RefCall' and gq >= 20: got.add('ref')
    for k in ('agree', 'weak', 'opposite', 'ref'):
        if k in got: return k
    return 'none'
cnt = collections.Counter()
with open(O, 'w') as w:
    w.write('contig\tpos\tref\talt\tsource\tdup\thifi\tont\n')
    for c, v in E.items():
        for p, rf, a, *_ in v:
            d = dup[(c, max(0, p - 1 - 50))]; h, o = call('hifi_blood', c, p, rf, a), call('ont_duplex', c, p, rf, a)
            w.write(f'{c}\t{p}\t{rf}\t{a}\t{src[(c, p)]}\t{"dup" if d else "unique"}\t{h}\t{o}\n'); cnt[(src[(c, p)], 'dup' if d else 'unique', h, o)] += 1
for k, v in sorted(cnt.items()): print(H, *k, v, sep='\t')
log("DONE")
