#!/usr/bin/env python3
# Windows of the paper caller (w500all per-window) with no chromosome at >= 5 alignments (not even the own one), by arm and tandem status
# (all_self.k500: >= 3 copies in the own flank at mash d <= 0.01). usage: python3 noaln_windows.py   (paths inside)
import gzip, collections, re
D = "/moosefs/guarracino/HPRCv2/PHR_III/flank5mb"
P = re.compile(r"^(.+_(chr[0-9XY]+)_(p|q)arm)\|(\d+)\|")
tand = set()
for l in gzip.open(f"{D}/kmer/all_self.k500.tsv.gz", "rt"):
    c = l.rstrip("\n").split("\t")
    if c[0] != "window" and c[3] != "NA" and int(c[3]) >= 3 and float(c[1]) <= 0.01:
        m = P.match(c[0]); tand.add((m.group(1), int(m.group(4))))
t = collections.defaultdict(collections.Counter)
for l in open(f"{D}/check/out/w500all.f773342.per_window.tsv"):
    c = l.rstrip("\n").split("\t")
    if c[0] == "seq": continue
    arm = re.search(r"_(chr[0-9XY]+)_(p|q)arm$", c[0]); arm = arm.group(1) + arm.group(2)
    k = (c[0], int(c[5]) // 5000); no = c[6] == "0"; td = k in tand
    t[arm][("noaln" if no else "aln", "tandem" if td else "unique")] += 1
tot = collections.Counter()
for a in t: tot.update(t[a])
def line(a, x):
    n0 = x["noaln", "tandem"] + x["noaln", "unique"]; nt = x["noaln", "tandem"] + x["aln", "tandem"]
    return f"{a:7} scanned {sum(x.values()):7}  no-alignment windows {n0:5} ({100*n0/max(1,sum(x.values())):.2f}%)  tandem windows {nt:5}  no-alignment rate in tandem {100*x['noaln','tandem']/max(1,nt):5.1f}%  in non-tandem {100*x['noaln','unique']/max(1,x['noaln','unique']+x['aln','unique']):5.2f}%"
print(line("ALL", tot))
for a in sorted(t, key=lambda a: -(t[a]["noaln", "tandem"] + t[a]["noaln", "unique"]))[:15]: print(line(a, t[a]))
