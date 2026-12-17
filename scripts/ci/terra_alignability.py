#!/usr/bin/env python3
"""Same-arm (allelic) alignability by distance from the telomere in one target-centric window PAF (TERRA section).

Same-arm record: query and target windows on the same arm, query != target. Distance from the telomere: p arm =
position, q arm = window length - position. Two bin rules, both printed:
  target  the midpoint of the target span is in the bin (the rule of the published table, response/notes/
          telomere_distance_profile.md, 'by distance on the target'; its '28-30 kb' row is target midpoint >= 28 kb)
  both    the midpoints of the query span and of the target span are both in the bin (telomere_end_ratio_curves.py)
Bins: 2 kb bins given on the command line, plus '>=28' (target midpoint at least 28 kb, target rule only).
Per bin: records, distinct individuals (name before the first '#'), median target span, median alignment block
length (PAF column 11). With KEEP, only records whose query is in KEEP count (final set, as stage_pafs.sh).
usage: terra_alignability.py PAF.gz KEEP|- BIN_KB [BIN_KB ...]
"""
import gzip, re, statistics, sys, time

ARM = re.compile(r"_(chr[0-9XY]+)_(parm|qarm)$")


def log(msg):
    print(f"[{time.strftime('%F %T %Z')}] {msg}", file=sys.stderr, flush=True)


def dist(name, length, mid):
    return mid if name.endswith("parm") else length - mid


paf, keep_path, bins = sys.argv[1], sys.argv[2], [int(b) for b in sys.argv[3:]]
keep = None if keep_path == "-" else set(l.strip() for l in open(keep_path))
log(f"start: {paf}, keep {keep_path} ({len(keep) if keep else 'all'} names), bins {bins} kb")
acc = {(r, b): [[], [], set()] for r in ("target", "both") for b in bins + [">=28"]}
n = dropped_keep = other_arm = 0
with gzip.open(paf, "rt") as fh:
    for line in fh:
        f = line.split("\t", 12)
        n += 1
        q, t = f[0], f[5]
        if keep is not None and q not in keep:
            dropped_keep += 1
            continue
        mq, mt = ARM.search(q), ARM.search(t)
        if q == t or not mq or not mt or mq.groups() != mt.groups():
            other_arm += 1
            continue
        dq = dist(q, int(f[1]), (int(f[2]) + int(f[3])) / 2)
        dt = dist(t, int(f[6]), (int(f[7]) + int(f[8])) / 2)
        keys = [("target", int(dt // 2000 * 2))] + ([("both", int(dt // 2000 * 2))] if dq // 2000 == dt // 2000 else [])
        if dt >= 28000:
            keys.append(("target", ">=28"))
        for k in keys:
            if k in acc:
                a = acc[k]
                a[0].append(int(f[8]) - int(f[7])); a[1].append(int(f[10])); a[2].add(q.split("#")[0])
log(f"read {n} records: {dropped_keep} dropped (query not in keep), {other_arm} not same-arm or self")
med = lambda v: statistics.median(v) if v else "NA"
for (rule, b), r in acc.items():
    if rule == "both" and b == ">=28":
        continue
    lab = b if b == ">=28" else f"{b}-{b + 2}"
    print(f"{paf.split('/')[-1]}\t{rule}\t{lab}\t{len(r[0])}\t{len(r[2])}\t{med(r[0])}\t{med(r[1])}")
log("done")
