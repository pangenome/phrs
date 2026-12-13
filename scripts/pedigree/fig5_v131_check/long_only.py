#!/usr/bin/env python3
"""Long-read-only v1.3.2 candidates of one haplotype (user rule 2026-12-08: HiFi AND ONT duplex agree).
usage: long_only.py HAP BCFTOOLS OUT_PREFIX
in: longdv/SM.{hifi_blood,ont_duplex}.pb.vcf.gz, v132_work/short/HAP.edits.vcf.gz, illumina/immune/HAP.mask.bed, illumina/dv/HAP.element_cell.pb.vcf.gz
keep: PASS 1/1 GQ>=20 with the same REF/ALT at the same POS in both technologies, no current edit within +-10 bp, outside the IG/TR/HLA mask.
out: PREFIX.vcf.gz (SRC=long_both, for edit_kmers.py) and PREFIX.tsv with the Element short-read call at the site."""
import sys, subprocess, collections, datetime, gzip
H, B, O = sys.argv[1:4]; SM = H.split('#')[0]
log = lambda m: print(f"[{datetime.datetime.now().isoformat(timespec='seconds')}] {H} {m}", file=sys.stderr, flush=True)
def q(args): return subprocess.run([B] + args, capture_output=True, text=True, check=True).stdout.splitlines()
L = {}
for t in ('hifi_blood', 'ont_duplex'):
    L[t] = {tuple(l.split('\t')[:4]) for l in q(['query', '-f', '%CHROM\t%POS\t%REF\t%ALT\n', '-i', 'FILTER="PASS" && GT="1/1" && FMT/GQ>=20', f'longdv/{SM}.{t}.pb.vcf.gz']) if l.startswith(H + '#')}
    log(f"{t}: {len(L[t])} PASS 1/1 GQ>=20 on {H}")
both = L['hifi_blood'] & L['ont_duplex']; log(f"both: {len(both)}")
ed = collections.defaultdict(list)
for l in q(['query', '-f', '%CHROM\t%POS\n', f'v132_work/short/{H}.edits.vcf.gz']): c, p = l.split('\t'); ed[c].append(int(p))
mask = collections.defaultdict(list)
for l in open(f'illumina/immune/{H}.mask.bed'): c, s, e, *_ = l.split(); mask[c].append((int(s), int(e)))
cnt = collections.Counter(); keep = []
for c, p, r, a in sorted(both, key=lambda x: (x[0], int(x[1]))):
    p = int(p)
    if any(abs(p - x) <= 10 for x in ed[c]): cnt['near_current_edit'] += 1; continue
    if any(s <= p - 1 < e for s, e in mask[c]): cnt['in_mask'] += 1; continue
    keep.append((c, p, r, a))
log(f"dropped {dict(cnt)}; kept {len(keep)}")
sr = {}
for l in q(['query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT\t%GQ]\n', f'illumina/dv/{H}.element_cell.pb.vcf.gz']):
    x = l.split('\t'); sr[(x[0], int(x[1]))] = x[2:]
with gzip.open(O + '.vcf.gz', 'wt') as v, open(O + '.tsv', 'w') as t:
    v.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'); t.write('contig\tpos\tref\talt\telement_call\n'); sc = collections.Counter()
    for c, p, r, a in keep:
        e = sr.get((c, p)); k = 'none' if e is None else ('same' if (e[0], e[1]) == (r, a) and e[2] == 'PASS' else f'{e[2]}_{e[3]}' if (e[0], e[1]) == (r, a) else 'other_allele')
        sc[k] += 1; v.write(f'{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\tSRC=long_both\n'); t.write(f'{c}\t{p}\t{r}\t{a}\t{k}\n')
log(f"Element short-read call at kept sites: {dict(sc)}"); log("DONE")
