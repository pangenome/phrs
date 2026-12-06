#!/usr/bin/env python3
"""R1-M8 detection power: summary of one spiked condition. For each target flank the insert covers distances [P, P + L) from the
telomere, with P = 0 for --mode telomere and P = the PHR length in the final call for --mode after_phr.
A target is detected partly when its PHR in the spiked call is longer than P, fully when it is also at least P + L - 5000
(window granularity). Prints counts and the median, minimum and maximum of (PHR - P) / L over the targets.
usage: spike_summary.py INSERT_TSV TARGETS_TXT CALLS_TSV MODE LABEL"""
import csv, statistics as st, sys
ins_f, tg_f, calls_f, mode, lab = sys.argv[1:6]
if mode not in ("telomere", "after_phr"): sys.exit(f"FATAL mode {mode}")
tg = [l.strip() for l in open(tg_f) if l.strip()]
ins = {r["flank"]: r for r in csv.DictReader(open(ins_f), delimiter="\t")}
ln = {r["seq"]: 0 if r["region_start"] == "." else int(r["region_end"]) - int(r["region_start"]) for r in csv.DictReader(open(calls_f), delimiter="\t")}
miss = [t for t in tg if t not in ln or t not in ins]
if miss: sys.exit(f"FATAL {len(miss)} targets without a call or an insert row, e.g. {miss[:3]}")
full = part = 0; frac = []
for t in tg:
    r = ins[t]; L = int(r["insert_end"]) - int(r["insert_start"])
    if L <= 0: sys.exit(f"FATAL {t}: insert length {L}")
    P = int(r["phr_length_final"]) if mode == "after_phr" else 0
    full += ln[t] > P and ln[t] >= P + L - 5000; part += ln[t] > P; frac.append((ln[t] - P) / L)
print(f"{lab}\ttargets {len(tg)}\tfull {full}\tpartly {part}\tmedian (PHR - P) / L {st.median(frac):.3f}\tmin {min(frac):.3f}\tmax {max(frac):.3f}")
