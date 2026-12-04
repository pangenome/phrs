#!/usr/bin/env python3
"""Single differences to put back to the released allele (user 2026-12-03): the family has only the released allele
(call_same_chr = released in family_sites.py) and the person's merqury error k-mers rise (kmers_fin > kmers_rel).

usage: revert_list.py SAMTOOLS D VERSION SAMPLE FAMILY_SITES_TSV FAMILY_FINAL_DIR EXCLUDE OUT_TSV
FAMILY_FINAL_DIR = the final the family check ran on (fin_start/fin_end are on it). EXCLUDE = comma list of change_id or
change_id:rel_start (or none): differences already handled elsewhere or in dropped changes.
Per difference: OLD = final allele, NEW = released allele (norm_VERSION), LEFT/RIGHT = final flanks of 20, 50, 100, 200 or 500 bp,
the shortest that makes LEFT+OLD+RIGHT occur once in the contig. out: one row per difference; log on stderr.
"""
import csv, subprocess, sys
S, D, V, SM, FS, FD, EX, OUT = sys.argv[1:9]; ex = set() if EX == "none" else set(EX.split(","))
def log(m): print(m, file=sys.stderr, flush=True)
def contig(fa, c): return "".join(subprocess.run([S, "faidx", fa, c], capture_output=True, text=True, check=True).stdout.split("\n")[1:])
rows = [r for r in csv.DictReader(open(FS), delimiter="\t") if r["call_same_chr"] == "released" and int(r["kmers_fin"]) > int(r["kmers_rel"])]
log(f"{SM}: {len(rows)} differences with family released + error k-mers up in {FS}")
cache = {}; n = 0
with open(OUT, "w") as o:
    o.write("sample\tchange_id\tcontig\trel_start\trel_end\tfin_start\tfin_end\top\tkmers_rel\tkmers_fin\tflank\tleft\told\tright\tnew\n")
    for r in rows:
        if r["change_id"] in ex or f"{r['change_id']}:{r['rel_start']}" in ex: log(f"excluded {r['change_id']} {r['contig']}:{r['rel_start']}"); continue
        c, h = r["contig"], r["contig"].split("#")[1]
        for k, f in (("f", f"{FD}/{SM}#{h}.fa.gz"), ("r", f"{D}/norm_{V}/{SM}#{h}.fa.gz")):
            if (k, c) not in cache: cache[(k, c)] = contig(f, c).upper()
        g, rel = cache[("f", c)], cache[("r", c)]; q0, q1, t0, t1 = (int(r[x]) for x in ("fin_start", "fin_end", "rel_start", "rel_end"))
        old, new = g[q0:q1], rel[t0:t1]
        for F in (20, 50, 100, 200, 500):
            L, R = g[max(0, q0 - F):q0], g[q1:q1 + F]
            if g.count(L + old + R) == 1: break
        else: sys.exit(f"ERROR {r['change_id']} {c}:{q0}-{q1}: context not unique with 500 bp flanks")
        o.write(f"{SM}\t{r['change_id']}\t{c}\t{t0}\t{t1}\t{q0}\t{q1}\t{r['op']}\t{r['kmers_rel']}\t{r['kmers_fin']}\t{F}\t{L}\t{old}\t{R}\t{new}\n"); n += 1
        log(f"{r['change_id']} {c} final {q0}-{q1} ({r['op']}, k-mers {r['kmers_rel']}->{r['kmers_fin']}): {len(old)} bp -> released {len(new)} bp, flank {F}")
log(f"{n} differences to revert -> {OUT}")
