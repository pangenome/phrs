#!/usr/bin/env python3
"""Put single differences back to the released allele (revert_list.py rows of one sample) on a final assembly.

usage: revert_apply.py SAMTOOLS BGZIP IN_DIR OUT_DIR REVERTS_TSV
Each LEFT+OLD+RIGHT must occur exactly once in its contig of IN_DIR (else exit) and the located OLD intervals must not overlap;
then OLD -> NEW, right to left. Contigs without reverts and contig order are copied unchanged. OUT_DIR must not exist.
Also writes OUT_DIR/reverts_applied.tsv (contig, 0-based start in IN_DIR, old bp, new bp, change_id). Log on stderr.
"""
import collections, csv, os, subprocess, sys
S, BG, ind, outd, RT = sys.argv[1:6]
def log(m): print(m, file=sys.stderr, flush=True)
def get(fa, c): return "".join(subprocess.run([S, "faidx", fa, c], capture_output=True, text=True, check=True).stdout.split("\n")[1:])
rows = list(csv.DictReader(open(RT), delimiter="\t")); by = collections.defaultdict(list)
for r in rows: by[r["contig"]].append(r)
sm = {r["sample"] for r in rows}
if len(sm) != 1: sys.exit(f"ERROR samples {sm} in {RT}")
sm = sm.pop(); os.makedirs(outd, exist_ok=False); out = open(f"{outd}/reverts_applied.tsv", "w"); out.write("contig\tstart\told_bp\tnew_bp\tchange_id\n")
for h in "12":
    fn = f"{sm}#{h}.fa.gz"; names = [l.split("\t")[0] for l in open(f"{ind}/{fn}.fai")]; nrev = 0
    with subprocess.Popen([BG, "-c"], stdin=subprocess.PIPE, stdout=open(f"{outd}/{fn}", "wb"), text=True) as z:
        for c in names:
            s = get(f"{ind}/{fn}", c)
            if c in by:
                u = s.upper(); loc = []
                for r in by[c]:
                    k = r["left"] + r["old"] + r["right"]; n = u.count(k)
                    if n != 1: sys.exit(f"ERROR {r['change_id']} {c} final {r['fin_start']}: context occurs {n} times in {ind}")
                    p = u.find(k) + len(r["left"]); loc.append((p, p + len(r["old"]), r))
                loc.sort(key=lambda x: x[0])
                for a, b in zip(loc, loc[1:]):
                    if b[0] < a[1]: sys.exit(f"ERROR overlapping reverts in {c} at {a[0]} and {b[0]}")
                for p, q, r in reversed(loc):
                    s = s[:p] + r["new"] + s[q:]; out.write(f"{c}\t{p}\t{q - p}\t{len(r['new'])}\t{r['change_id']}\n"); nrev += 1
                    log(f"{c}: {r['change_id']} at {p} (rows {r['fin_start']}) {q - p} bp -> {len(r['new'])} bp released")
            z.stdin.write(f">{c}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
    subprocess.run([S, "faidx", f"{outd}/{fn}"], check=True); log(f"{fn}: {nrev} reverts")
out.close(); n = sum(1 for _ in open(f"{outd}/reverts_applied.tsv")) - 1
if n != len(rows): sys.exit(f"ERROR {n} reverts applied, {len(rows)} listed")
log(f"wrote {outd}: {n} reverts")
